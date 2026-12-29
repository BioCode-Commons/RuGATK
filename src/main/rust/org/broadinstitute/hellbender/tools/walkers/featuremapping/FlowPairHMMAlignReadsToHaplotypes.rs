//! Read-by-haplotype likelihoods for one sample of reads. The two flow
//! engines share the indexed caller's scoring code but do not normalize,
//! filter or clip reads to coordinates in this FASTA-backed walker.
#![allow(non_snake_case)]
use crate::{
    allele_likelihood_writer_native::AlleleLikelihoodWriter,
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    concise_allele_likelihood_writer_native::ConciseAlleleLikelihoodWriter,
    failure::{Failure, HtsResult},
    flow_based_alignment_argument_collection_native::FlowBasedAlignmentArgumentCollection,
    flow_based_alignment_likelihood_engine_native::FlowBasedAlignmentLikelihoodEngine,
    flow_based_hmm_engine_native::FlowBasedHMMEngine,
    haplotype_native::Haplotype,
    likelihood_engine_argument_collection_native::{
        check_enum, LikelihoodEngineArgumentCollection, ENGINES,
    },
    main_program::ToolUsage,
    queryname_sam::{exception, run_cli_with_usage, scalarGATKPath},
    read_walker_native::{
        filter_options::native::checkResolvedInstances,
        sam::{sam_specs, ReadToolOptions, ReadTraversal},
    },
    trimmed_reads_reader::TrimmedRead,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        reference::{FastaSequenceFile, ReferenceSequenceFile},
        util::{IOUtilError, Log, LogLevel},
        SAMFileHeader, SAMRecord,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{collections::HashMap, ffi::OsString, io, process::ExitCode};

const BUFFER_SIZE_LIMIT: usize = 50;
const USAGE: ToolUsage = ToolUsage::FlowPairHMMAlignReadsToHaplotypes;

enum Engine {
    Flow(FlowBasedAlignmentLikelihoodEngine),
    Hmm(Box<FlowBasedHMMEngine>),
}
enum Output {
    Full(AlleleLikelihoodWriter),
    Concise(ConciseAlleleLikelihoodWriter),
}

struct Arguments {
    fbargs: FlowBasedAlignmentArgumentCollection,
    likelihood: LikelihoodEngineArgumentCollection,
}
impl Arguments {
    fn parse(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        check_enum(args, "aligner", "Implementation", ENGINES)?;
        let mut fbargs = FlowBasedAlignmentArgumentCollection::parse(args)?;
        fbargs.flow.keepBoundaryFlows = true;
        fbargs.trimToHaplotype = false;
        fbargs.exactMatching = true;
        let likelihood = LikelihoodEngineArgumentCollection::parse(args)?;
        Ok(Self { fbargs, likelihood })
    }
}

struct FlowPairHMMAlignReadsToHaplotypes {
    sequenceHeader: SAMFileHeader,
    aligner: Engine,
    outputWriter: Output,
    haplotypeList: Vec<Haplotype>,
    haplotypeToName: Vec<String>,
    readBuffer: Vec<TrimmedRead>,
    writeHeader: bool,
    readCount: i32,
}

impl FlowPairHMMAlignReadsToHaplotypes {
    fn traverse(
        args: &ParsedArguments<'_>,
        bound: Arguments,
        options: ReadToolOptions,
    ) -> HtsResult<()> {
        use crate::tool_status::{warnOnToolStatus, ToolStatus};
        match args.get("verbosity") {
            Some("ERROR") => {}
            _ => warnOnToolStatus(
                "FlowPairHMMAlignReadsToHaplotypes",
                ToolStatus::Experimental,
            ),
        }
        let ReadTraversal {
            mut source,
            regions,
            unmapped,
            mut filters,
        } = options.open(args, USAGE)?;
        let mut walker = Self::onTraversalStart(source.getHeader(), args, bound)?;
        checkResolvedInstances(args)?;
        source.traverse_owned(&regions, unmapped, &mut filters, &mut walker, Self::apply)?;
        walker.onTraversalSuccess()?;
        source.close()
    }

    fn onTraversalStart(
        header: &SAMFileHeader,
        args: &ParsedArguments<'_>,
        bound: Arguments,
    ) -> HtsResult<Self> {
        let path = |s: &str| HtsPath::new(s).map_err(|e| Failure(2, e.to_string()));
        let output = path(args.get("output").filter(|s| *s != "null").ok_or_else(|| {
            exception(
                "java.lang.IllegalArgumentException",
                "Null object is not allowed here.",
            )
        })?)?;
        let file =
            AlleleLikelihoodWriter::new(output.toPath().map_err(|e| Failure(2, e.to_string()))?)?;
        let outputWriter = if args.get("concise-output-format") == Some("true") {
            Output::Concise(ConciseAlleleLikelihoodWriter(file))
        } else {
            Output::Full(file)
        };
        let source = path(scalarGATKPath(args, "haplotypes").ok_or_else(||
            exception("java.lang.NullPointerException", r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "this.haplotypesFa" is null"#))?)?;
        let fasta = source.toPath().map_err(|e| Failure(2, e.to_string()))?;
        let (mut haplotypeFile, mut next) = FastaSequenceFile::openWithFirstSequence(fasta, false)
            .map_err(|e| {
                let mut err = exception(e.getClassName(), &e);
                if let Some(cause) = e
                    .getCause()
                    .and_then(|c| c.downcast_ref::<IOUtilError>())
                    .and_then(IOUtilError::getCause)
                {
                    let class = match cause.kind() {
                        io::ErrorKind::NotFound => "NoSuchFileException",
                        io::ErrorKind::PermissionDenied => "AccessDeniedException",
                        _ => "FileSystemException",
                    };
                    err.1.push_str(&format!(
                        "\nCaused by: java.nio.file.{class}: {}",
                        fasta.display()
                    ));
                }
                err
            })?;
        let mut haplotypeList = Vec::new();
        let mut nameMap = HashMap::<Vec<u8>, (String, [bool; 2])>::new();
        let reference = args.get("ref-haplotype").filter(|s| *s != "null");
        while let Some(seq) = next {
            let isRef = reference == Some(seq.getName());
            let hap = Haplotype::new(seq.getBases(), isRef)?;
            // Haplotype equality includes reference status. IndexedAlleleList
            // keeps the first equal allele, while the base-to-name map keeps
            // the last FASTA name regardless of reference status.
            let (name, seen) = nameMap.entry(hap.getBases().to_vec()).or_default();
            name.clear();
            name.push_str(seq.getName());
            if !std::mem::replace(&mut seen[usize::from(isRef)], true) {
                haplotypeList.push(hap);
            }
            next = haplotypeFile
                .nextSequence()
                .map_err(|e| exception(e.getClassName(), e))?;
        }
        let haplotypeToName = haplotypeList
            .iter()
            .map(|h| nameMap[h.getBases()].0.clone())
            .collect();
        let aligner = match args.get("aligner").unwrap_or("FlowBased") {
            "FlowBased" => Engine::Flow(FlowBasedAlignmentLikelihoodEngine::new(
                bound.fbargs,
                10000.0,
            )?),
            "FlowBasedHMM" => {
                let model = bound.likelihood
                    .pcrErrorModel
                    .ok_or_else(|| exception("java.lang.NullPointerException",
                        r#"Cannot invoke "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PairHMMLikelihoodCalculationEngine$PCRErrorModel.hasRateFactor()" because "this.pcrErrorModel" is null"#))?;
                Engine::Hmm(Box::new(FlowBasedHMMEngine::new(
                    bound.fbargs,
                    bound.likelihood.gcpHMM,
                    10000.0,
                    model,
                    None,
                    bound.likelihood.minUsableIndelScoreToUse,
                    bound.likelihood.flatDeletionPenalty,
                    bound.likelihood.flatInsertionPenalty,
                )?))
            }
            _ => {
                return Err(exception(
                    "java.lang.RuntimeException",
                    "Accepted engines are FlowBasedHMM or FlowBased",
                ))
            }
        };
        // Only the read groups are needed for an empty final block.
        let mut sequenceHeader = SAMFileHeader::new();
        sequenceHeader.setReadGroups(header.getReadGroups().iter().cloned());
        Ok(Self {
            sequenceHeader,
            aligner,
            outputWriter,
            haplotypeList,
            haplotypeToName,
            readBuffer: Vec::with_capacity(BUFFER_SIZE_LIMIT),
            writeHeader: true,
            readCount: 0,
        })
    }

    fn apply(&mut self, read: SAMRecord) -> HtsResult<()> {
        self.readBuffer.push(TrimmedRead::untrimmed(read));
        self.readCount = self.readCount.wrapping_add(1);
        if self.readBuffer.len() == BUFFER_SIZE_LIMIT {
            self.writeBlock()?;
        }
        Ok(())
    }

    fn calculateLikelihoods(&mut self) -> HtsResult<SampleEvidenceLikelihoods> {
        match &mut self.aligner {
            Engine::Flow(engine) => engine.computeReadLikelihoodsForFasta(
                &self.haplotypeList,
                &self.sequenceHeader,
                &self.readBuffer,
            ),
            Engine::Hmm(engine) => engine.computeReadLikelihoodsForFasta(
                &self.haplotypeList,
                &self.sequenceHeader,
                &self.readBuffer,
            ),
        }
    }

    fn writeBlock(&mut self) -> HtsResult<()> {
        let likelihoods = self.calculateLikelihoods()?;
        let start = self.readCount.wrapping_sub(BUFFER_SIZE_LIMIT as i32);
        match &mut self.outputWriter {
            Output::Full(writer) => writer.writeAlleleLikelihoodsAsMatrix(
                &likelihoods,
                &self.readBuffer,
                &self.haplotypeToName,
                self.writeHeader,
                start,
            ),
            Output::Concise(writer) => writer.writeAlleleLikelihoodsAsMatrix(
                &likelihoods,
                &self.readBuffer,
                &self.haplotypeToName,
                &self.haplotypeList,
                self.writeHeader,
                start,
            ),
        }
        .map_err(AlleleLikelihoodWriter::writeError)?;
        self.writeHeader = false;
        self.readBuffer.clear();
        Ok(())
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        // Also computes the empty matrix for zero or exactly 50*n reads.
        self.writeBlock()
    }
}

pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    let mut specs = sam_specs(
        false,
        &[
            Spec::new("haplotypes", "H", false, false).taggable(),
            Spec::new("ref-haplotype", "", false, false),
            Spec::new("concise-output-format", "", true, false),
            Spec::new("aligner", "E", false, false),
        ],
    );
    specs.extend_from_slice(LikelihoodEngineArgumentCollection::ARGUMENTS);
    specs.extend_from_slice(ReadToolOptions::ARGUMENTS);
    specs.extend(FlowBasedAlignmentArgumentCollection::arguments());
    for s in &mut specs {
        // Required fields are checked after binding, in Java declaration order.
        if matches!(s.name, "input" | "output") {
            s.required = false;
        }
        if matches!(s.name, "input" | "reference" | "read-index" | "tmp-dir") {
            *s = s.taggable();
        }
    }
    run_cli_with_usage(
        argv,
        &specs,
        crate::gkl_bgzf::Level::Writer,
        Some(USAGE),
        |args| {
            for warning in &args.warnings {
                crate::gatk_annotation_plugin_native::warning(
                    "NamedArgumentDefinition",
                    format_args!("{warning}"),
                );
            }
            let bind = || {
                let bound = Arguments::parse(args)?;
                let options = ReadToolOptions::bind(args)?;
                Ok((bound, options))
            };
            let level = match args.get("verbosity").unwrap_or("INFO") {
                "null" => None,
                value => Some(LogLevel::valueOf(value).map_err(|_| {
                    USAGE.print_parse_error_usage();
                    Failure(1, format!("Argument verbosity has a bad value: {value}. '{value}' is not a valid value for LogLevel. Allowed values are Possible values: {{ERROR, WARNING, INFO, DEBUG}} "))
                })?),
            };
            let (bound, options) =
                bind().inspect_err(|err| ReadToolOptions::binding_error(args, USAGE, err))?;
            for (key, missing) in [
                ("haplotypes", !args.has("haplotypes")),
                ("output", !args.has("output")),
                ("input", args.values("input").is_empty()),
            ] {
                if missing {
                    let err = Failure(
                        1,
                        format!("Argument {key} was missing: Argument '{key}' is required"),
                    );
                    USAGE.print_read_interval_error_usage(args, &err);
                    return Err(err);
                }
            }
            Ok((bound, options, level))
        },
        |args, _, (bound, options, level)| {
            let level = level.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            Log::withLogLevel(level, || {
                FlowPairHMMAlignReadsToHaplotypes::traverse(args, bound, options)
            })
        },
    )
}

//! Structural variant assembly, contig parsing, evidence annotation and VCF output.
#![allow(non_snake_case)]
use crate::{
    annotated_variant_producer::annotateBreakpointBasedCallsWithImpreciseEvidenceLinks,
    cnv_input_reader::loadCNVCalls,
    evidence_target_link::EvidenceTargetLink,
    failure::{DetailedFailure, Failure, HtsResult},
    imprecise_variant_detector::callImpreciseDeletionFromEvidenceLinks,
    paired_stranded_interval_tree::PairedStrandedIntervalTree,
    reference_multi_spark_source::ReferenceMultiSparkSource,
    sv_annotation_utils::getSampleId,
    sv_discovery_input_metadata::{
        DiscoverVariantsFromContigAlignmentsArgumentCollection as Args, ReadMetadata,
        SvDiscoveryInputMetaData,
    },
    sv_interval::SVInterval,
    sv_vcf_reader::LabeledSVIntervalTree,
    sv_vcf_writer::writeVCF,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMFileHeader,
    variant::{variantcontext::VariantContext, vcf::VCFMetadataLine},
};
use std::path::Path;

/// Spark broadcasts the validated tree. The local driver can lend it to
/// every consumer and avoid another VCF read.
pub fn broadcastCNVCalls(
    header: &SAMFileHeader,
    cnvCallsFile: Option<&str>,
) -> HtsResult<Option<LabeledSVIntervalTree<VariantContext>>> {
    cnvCallsFile
        .map(|path| loadCNVCalls(Some(path), header))
        .transpose()
}

pub fn makeEvidenceLinkTree(
    evidenceTargetLinks: Option<Vec<EvidenceTargetLink>>,
) -> Option<PairedStrandedIntervalTree<EvidenceTargetLink>> {
    evidenceTargetLinks.map(|links| {
        let mut tree = PairedStrandedIntervalTree::new();
        for link in links {
            tree.put(link.getPairedStrandedIntervals(), link);
        }
        tree
    })
}

/// The already loaded CNV tree and paired links stay with the caller.
/// Only one level of the output path is created, just as in IOUtils.createDirectory.
#[allow(clippy::too_many_arguments)]
pub fn getSvDiscoveryInputData<'s, 'p, F>(
    variantsOutDir: &str,
    headerForReads: &'s SAMFileHeader,
    reference: &'s ReferenceMultiSparkSource<'p, F>,
    readMetadata: &'s ReadMetadata,
    assembledIntervals: &'s [SVInterval],
    evidenceTargetLinks: Option<&'s mut PairedStrandedIntervalTree<EvidenceTargetLink>>,
    cnvCallsBroadcast: Option<&'s LabeledSVIntervalTree<VariantContext>>,
    crossContigsToIgnoreFile: Option<&str>,
    discoverStageArgs: &'s Args,
    defaultToolVCFHeaderLines: &'s [VCFMetadataLine],
    localLogger: &'s dyn Fn(&str),
) -> HtsResult<SvDiscoveryInputMetaData<'s, 'p, F>> {
    let path = Path::new(if variantsOutDir.is_empty() {
        "."
    } else {
        variantsOutDir
    });
    if !path.exists() {
        std::fs::create_dir(path).map_err(|error| {
            use std::io::ErrorKind;
            // The wrapper uses the original argument, while the cause
            // is rendered by java.nio.file.Path without its trailing slash.
            let name = variantsOutDir.trim_end_matches('/');
            let cause = match error.kind() {
                ErrorKind::NotFound => format!("java.nio.file.NoSuchFileException: {name}"),
                ErrorKind::PermissionDenied => format!("java.nio.file.AccessDeniedException: {name}"),
                ErrorKind::AlreadyExists => format!("java.nio.file.FileAlreadyExistsException: {name}"),
                _ => {
                    let message = error.to_string();
                    let reason = message.split(" (os error ").next().unwrap_or(&message);
                    format!("java.nio.file.FileSystemException: {name}: {reason}")
                }
            };
            DetailedFailure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Failed to create output directory {variantsOutDir} though it does not yet exist"
            ), Some(cause))
        })?;
    }
    let separator = if variantsOutDir.ends_with('/') {
        ""
    } else {
        "/"
    };
    let sample = getSampleId(headerForReads)?.unwrap_or("null");
    let outputPrefixWithSampleName = format!("{variantsOutDir}{separator}{sample}_");
    SvDiscoveryInputMetaData::new(
        discoverStageArgs,
        crossContigsToIgnoreFile,
        outputPrefixWithSampleName,
        Some(readMetadata),
        Some(assembledIntervals),
        evidenceTargetLinks,
        cnvCallsBroadcast,
        headerForReads,
        reference,
        defaultToolVCFHeaderLines,
        Some(localLogger),
    )
}

/// Annotation consumes matching links before the remaining links are
/// evaluated. A missing link tree skips both operations. An empty tree
/// still goes through annotation, including validation and logging.
pub fn processEvidenceTargetLinks<F>(
    assemblyBasedVariants: Vec<VariantContext>,
    svDiscoveryInputMetaData: &mut SvDiscoveryInputMetaData<'_, '_, F>,
    assemblyImpreciseEvidenceOverlapUncertainty: i32,
    impreciseVariantEvidenceThreshold: i32,
    maxCallableImpreciseVariantDeletionSize: i32,
) -> HtsResult<Vec<VariantContext>> {
    let reference = svDiscoveryInputMetaData.getReferenceData();
    let refDict = reference.getReferenceSequenceDictionaryBroadcast();
    let source = reference.getReferenceBroadcast();
    let logger = svDiscoveryInputMetaData.getToolLogger();
    let sample = svDiscoveryInputMetaData.getSampleSpecificDataMut();
    let metadata = sample.getReadMetadata();
    let Some(links) = sample.getEvidenceTargetLinks() else {
        return Ok(assemblyBasedVariants);
    };
    let metadata = metadata.ok_or_else(|| {
        Failure(
            69,
            "The evidence-link stage requires the original read metadata.".into(),
        )
    })?;
    let logger = logger
        .ok_or_else(|| Failure(69, "The evidence-link stage requires a tool logger.".into()))?;
    let mut annotatedVariants = annotateBreakpointBasedCallsWithImpreciseEvidenceLinks(
        assemblyBasedVariants,
        links,
        Some((&metadata.header, metadata.getMaxMedianFragmentSize())),
        refDict,
        assemblyImpreciseEvidenceOverlapUncertainty,
        logger,
    )?;
    let impreciseVariants = callImpreciseDeletionFromEvidenceLinks(
        links,
        metadata.header.getSequenceDictionary(),
        source,
        impreciseVariantEvidenceThreshold,
        maxCallableImpreciseVariantDeletionSize,
        logger,
    )?;
    annotatedVariants.extend(impreciseVariants);
    Ok(annotatedVariants)
}

/// The output prefix used by this driver already contains the sample ID.
pub fn writeAnnotatedVariants<F>(
    metadata: &SvDiscoveryInputMetaData<'_, '_, F>,
    annotatedVariants: Vec<VariantContext>,
) -> HtsResult<()> {
    let mut logger = metadata.getToolLogger();
    writeVCF(
        annotatedVariants,
        &format!("{}inv_del_ins.vcf", metadata.getOutputPath()),
        metadata
            .getReferenceData()
            .getReferenceSequenceDictionaryBroadcast(),
        metadata.getDefaultToolVCFHeaderLines().iter().cloned(),
        logger.as_mut().map(|sink| sink as &mut dyn FnMut(&str)),
    )
}

#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
pub mod assembly {
    use super::{Args, HtsResult, SAMFileHeader};
    use crate::{
        aligned_assembly_or_excuse::{forEachAssemblyContig, AlignedAssemblyOrExcuse},
        find_breakpoint_evidence_spark::assembly::{
            gatherEvidenceAndWriteContigSamFile, AssembledEvidenceResults,
        },
        gatk_spark_tool::GATKSparkTool,
        spark_context_factory::LocalSparkContext,
        structural_variation_discovery_arguments::FindBreakpointEvidenceSparkArgumentCollection,
        sv_aligned_contig::AlignedContig,
        sv_aligned_contig_generator::AlignedContigGenerator,
    };
    use ruhtsjdk::htsjdk::samtools::{SAMReadGroupRecord, SAMRecord};
    use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
    use std::sync::Arc;

    pub struct InMemoryAlignmentParser<'a> {
        pub assemblies: &'a [AlignedAssemblyOrExcuse],
        pub header: &'a SAMFileHeader,
    }

    fn parse_contig(records: &[SAMRecord]) -> HtsResult<Option<AlignedContig>> {
        let selected: Vec<_> = records
            .iter()
            .filter(|r| !r.getReadUnmappedFlag() && !r.isSecondaryAlignment())
            .collect();
        if selected.is_empty() {
            return Ok(None);
        }
        AlignedContig::parseReadsAndOptionallySplitGappedAlignments(
            &selected,
            Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY,
            true,
        )
        .map(Some)
    }

    impl AlignedContigGenerator for InMemoryAlignmentParser<'_> {
        fn getAlignedContigs(&self) -> HtsResult<Vec<AlignedContig>> {
            let clean = Arc::new(SAMFileHeader::withSequenceDictionary(
                self.header.getSequenceDictionary().clone(),
            ));
            let group = SAMReadGroupRecord::new("GATKSVContigAlignments");
            let mut parsed = Vec::new();
            forEachAssemblyContig(self.assemblies, &clean, &group, |records| {
                if let Some(contig) = parse_contig(&records)? {
                    parsed.push(contig);
                }
                Ok(())
            })?;
            Ok(parsed)
        }
    }

    pub(crate) fn assembleAndParse(
        context: &LocalSparkContext,
        ctx: GATKSparkTool,
        args: &ParsedArguments,
        params: FindBreakpointEvidenceSparkArgumentCollection,
    ) -> HtsResult<(AssembledEvidenceResults, Vec<AlignedContig>)> {
        let path = args
            .get("contig-sam-file")
            .ok_or("Missing contig-sam-file")?;
        let results = gatherEvidenceAndWriteContigSamFile(context, ctx, args, params, Some(path))?;
        let parsed = InMemoryAlignmentParser {
            assemblies: &results.assemblies,
            header: &results.metadata.header,
        }
        .getAlignedContigs()?;
        Ok((results, parsed))
    }
    use crate::{
        discover_variants_from_contig_alignments_sam_spark::{self as discovery, Mode},
        failure::Failure,
        reference_multi_spark_source::ReferenceMultiSparkSource,
        reference_window_functions::IDENTITY_FUNCTION,
        spark_command_line_program::SparkCommandLineProgram,
        sv_contig_chimeric_alignment_interpreter::discoverVariantsFromChimeras,
        sv_discovery_utils::TruthEvaluation,
        variant_walker::native::{report, user},
    };
    use ruhtsjdk::htsjdk::io::HtsPath;
    use rupicard_barclay::argparser::command_line_argument_parser::{
        ArgumentSpec as Spec, CommandLineArgumentParser,
    };

    const NAME: &str = "StructuralVariationDiscoveryPipelineSpark";
    fn fields() -> Vec<Spec<'static>> {
        let mut fields = discovery::specs(Mode::Iterative);
        fields.extend(crate::structural_variation_discovery_arguments::ARGUMENTS);
        crate::find_breakpoint_evidence_spark::assembly::extendArguments(&mut fields);
        fields.push(Spec::new("contig-sam-file", "", false, false).required());
        fields.push(Spec::new("exp-interpret", "", true, false));
        fields
    }

    fn runTool(context: &LocalSparkContext, args: &ParsedArguments) -> HtsResult<()> {
        let settings = discovery::discoverySettings(Mode::Iterative, args)?;
        if args.has("external-evidence") && args.has("cnv-calls") {
            return Err(Failure(3,"java.lang.IllegalArgumentException: Please only specify one of externalEvidenceFile or cnvCallsFile".into()));
        }
        let params = FindBreakpointEvidenceSparkArgumentCollection::new(args)?;
        let ctx = GATKSparkTool::initializeInputs(context, args, &["WellformedReadFilter"])?;
        let (results, contigs) = assembleAndParse(context, ctx, args, params)?;
        if results.assemblies.is_empty() || contigs.is_empty() {
            return Ok(());
        }
        let header = &results.metadata.header;
        let cnv = super::broadcastCNVCalls(header, args.get("cnv-calls"))?;
        let mut tree = super::makeEvidenceLinkTree(Some(results.links));
        let spec = HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
        let reference = ReferenceMultiSparkSource::new(&spec, IDENTITY_FUNCTION)?;
        let mut lines = Vec::new();
        let mut options = Mode::Iterative.options();
        for field in &fields() {
            if !options.iter().any(|(key, _)| *key == field.name) && args.has(field.name) {
                options.push((field.name, None));
            }
        }
        crate::variant_walker_base_native::getDefaultToolVCFHeaderLines(
            &mut lines, args, NAME, &options,
        )?;
        let logger = |s: &str| {
            if !matches!(args.get("verbosity"), Some("ERROR" | "WARNING" | "OFF")) {
                eprintln!("{s}");
            }
        };
        let mut metadata = super::getSvDiscoveryInputData(
            args.get("output").ok_or("Missing output")?,
            header,
            &reference,
            &results.metadata,
            &results.intervals,
            tree.as_mut(),
            cnv.as_ref(),
            args.get("cross-contigs-to-ignore"),
            &settings.thresholds,
            &lines,
            &logger,
        )?;
        let truth = args.get("truth-vcf").map(|vcf| TruthEvaluation {
            vcf,
            padding: settings.padding,
        });
        let precise = discoverVariantsFromChimeras(&metadata, &contigs, truth)?;
        drop(contigs);
        let calls = super::processEvidenceTargetLinks(
            precise,
            &mut metadata,
            settings.uncertainty,
            settings.evidence,
            settings.length,
        )?;
        super::writeAnnotatedVariants(&metadata, calls)?;

        // GATK 4.7 tests the boxed Boolean for null. Both true and false
        // enter this branch, including the default false value.
        let mut raw = Vec::new();
        let group = SAMReadGroupRecord::new("GATKSVContigAlignments");
        forEachAssemblyContig(&results.assemblies, header, &group, |records| {
            raw.extend(records);
            Ok(())
        })?;
        metadata.updateOutputPath(format!(
            "{}experimentalInterpretation_",
            metadata.getOutputPath()
        ));
        crate::sv_discover_from_local_assembly::runTool(
            &metadata,
            &raw,
            truth,
            args.get("debug-mode") == Some("true"),
            true,
        )
    }

    fn instanceMain(raw: &[String]) -> HtsResult<()> {
        let specs = fields();
        let args = CommandLineArgumentParser::new(&specs)
            .parseArgumentsWithPlugins(raw, |_| Ok(()))
            .map_err(|e| Failure(1, e.message))?;
        if args.get("help") == Some("true") {
            eprintln!("USAGE: {NAME} -I <reads> -R <reference> -O <directory> --contig-sam-file <sam-or-bam> --aligner-index-image <image> --kmers-to-ignore <file>");
            for spec in &specs {
                eprintln!(
                    "--{}{}{}",
                    spec.name,
                    if spec.flag { " <Boolean>" } else { " <value>" },
                    if spec.required { " (required)" } else { "" }
                );
            }
            return Ok(());
        }
        if args.get("version") == Some("true") {
            eprintln!("Version:4.7.0.0");
            return Ok(());
        }
        crate::command_line_program_native::checkTempDir(crate::queryname_sam::scalarGATKPath(
            &args, "tmp-dir",
        ))?;
        crate::reads_spark_sink::validateArguments(&args)?;
        SparkCommandLineProgram::new(NAME, &args).doWork(&args, |context| runTool(context, &args))
    }
    pub(crate) fn run_cli_os(argv: &[std::ffi::OsString]) -> std::process::ExitCode {
        let raw = argv
            .iter()
            .map(|s| {
                s.to_str()
                    .map(str::to_owned)
                    .ok_or_else(|| Failure(1, "Invalid UTF-8 argument".into()))
            })
            .collect::<HtsResult<Vec<_>>>();
        report(raw.and_then(|values| instanceMain(&values)))
    }

    #[cfg(test)]
    mod tests {
        use super::*;
        use crate::{bwa_mem_alignment::BwaMemAlignment, bwa_mem_alignment_utils::applyAlignment};
        use ruhtsjdk::htsjdk::samtools::{SAMSequenceDictionary, SAMSequenceRecord};

        fn header() -> Arc<SAMFileHeader> {
            let dict =
                SAMSequenceDictionary::fromSequences(vec![
                    SAMSequenceRecord::new("20", 1000).unwrap()
                ])
                .unwrap();
            Arc::new(SAMFileHeader::withSequenceDictionary(dict))
        }

        fn hit(flags: i32, start: i32, cigar: &str) -> SAMRecord {
            let a = BwaMemAlignment {
                samFlag: flags,
                refId: 0,
                refStart: start,
                refEnd: start + 50,
                seqStart: 0,
                seqEnd: 100,
                mapQual: 60,
                nMismatches: 0,
                alignerScore: 50,
                suboptimalScore: 0,
                cigar: Some(cigar),
                mdTag: None,
                xaTag: None,
                mateRefId: -1,
                mateRefStart: -1,
                templateLen: 0,
            };
            applyAlignment(
                "asm000002:tig00001",
                &[b'A'; 100],
                None,
                None,
                &a,
                &["20".into()],
                &header(),
                false,
                false,
            )
            .unwrap()
        }

        #[test]
        fn keep_supplementary_and_discard_secondary_and_unmapped() {
            let mut unmapped = SAMRecord::new(header());
            unmapped.setFlags(4);
            assert!(parse_contig(&[unmapped, hit(256, 440, "100M")])
                .unwrap()
                .is_none());
            let c = parse_contig(&[
                hit(2048, 300, "50S50M"),
                hit(0, 100, "50M50S"),
                hit(256, 40, "100M"),
            ])
            .unwrap()
            .unwrap();
            assert_eq!(c.getContigName(), "asm000002:tig00001");
            assert_eq!(c.getContigSequence(), &[b'A'; 100]);
            assert_eq!(c.getAlignments().len(), 2);
            assert!(parse_contig(&[hit(2048, 300, "50S50M")]).is_err());
        }

        #[test]
        fn split_at_default_sv_length_and_skip_failed_assemblies() {
            for (cigar, n) in [("50M49D50M", 1), ("50M50D50M", 2)] {
                assert_eq!(
                    parse_contig(&[hit(0, 100, cigar)])
                        .unwrap()
                        .unwrap()
                        .getAlignments()
                        .len(),
                    n
                );
            }
            let skipped = AlignedAssemblyOrExcuse::Excuse {
                interval_id: 7,
                message: "no contigs".into(),
            };
            let parser = InMemoryAlignmentParser {
                assemblies: &[skipped],
                header: &header(),
            };
            assert!(parser.getAlignedContigs().unwrap().is_empty());
        }

        /// Run in an isolated working directory. Each line of the fixture file
        /// is one argument, with paths resolved against the working directory.
        #[test]
        #[ignore = "requires a trusted BWA image, native BWA library and an external BAM fixture"]
        fn assemble_and_parse_real_reads() {
            use rupicard_barclay::argparser::command_line_argument_parser::{
                ArgumentSpec as Spec, CommandLineArgumentParser,
            };
            use std::io::Write;
            let path = std::env::var_os("RUGATK_SV_FIXTURE_ARGS").unwrap();
            let raw: Vec<String> = std::fs::read_to_string(path)
                .unwrap()
                .lines()
                .map(str::to_owned)
                .collect();
            let mut specs = vec![
                Spec::new("input", "I", false, true).required(),
                Spec::new("contig-sam-file", "", false, false).required(),
            ];
            specs.extend(crate::structural_variation_discovery_arguments::ARGUMENTS);
            crate::find_breakpoint_evidence_spark::assembly::extendArguments(&mut specs);
            let args = CommandLineArgumentParser::new(&specs)
                .parseArguments(&raw)
                .unwrap();
            let params = FindBreakpointEvidenceSparkArgumentCollection::new(&args).unwrap();
            let context = LocalSparkContext {
                workers: 2,
                maxTaskFailures: 1,
                javaSerializer: false,
            };
            let ctx = GATKSparkTool::initializeInputs(&context, &args, &["WellformedReadFilter"])
                .unwrap();
            let (results, contigs) = assembleAndParse(&context, ctx, &args, params).unwrap();
            assert!(!results.intervals.is_empty());
            assert!(!contigs.is_empty());
            let mut out = std::io::BufWriter::new(std::fs::File::create_new("parsed.tsv").unwrap());
            for c in contigs {
                assert!(!c.getAlignments().is_empty());
                write!(
                    out,
                    "{}\t{}",
                    c.getContigName(),
                    std::str::from_utf8(c.getContigSequence()).unwrap()
                )
                .unwrap();
                for a in c.getAlignments() {
                    write!(out, "\t{}", a.toPackedString()).unwrap();
                }
                writeln!(out).unwrap();
            }
            out.flush().unwrap();
        }
    }
}

//! GroundTruthReadsBuilder for flow-tagged, indexed local human reads.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::sam_error,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{
    CigarElement, CigarOperator, SAMRecord, SAMSequenceDictionary, SAMTagValue,
};

const EXTRA_FILL_FROM_HAPLOTYPE: i32 = 50;

/// Only the locations of the original ReferenceContext and Haplotype are
/// needed here. The two output windows remain lazy until their bases are used.
pub struct ScoredHaplotype<'a> {
    pub referenceInterval: &'a SimpleInterval,
    pub haplotypeLocation: &'a SimpleInterval,
    pub clippedRef: Option<SimpleInterval>,
    pub unclippedRef: Option<SimpleInterval>,
}

impl<'a> ScoredHaplotype<'a> {
    pub fn new(
        referenceInterval: &'a SimpleInterval,
        haplotypeLocation: &'a SimpleInterval,
    ) -> Self {
        Self {
            referenceInterval,
            haplotypeLocation,
            clippedRef: None,
            unclippedRef: None,
        }
    }
}

pub struct GroundTruthReadsBuilder {
    pub outputFlowLength: i32,
    pub haplotypeOutputPaddingSize: i32,
    pub fillSoftclippedReads: bool,
    pub fillTrimmedReads: bool,
    pub fillTrimmedReadsQ: bool,
    pub fillTrimmedReadsZ: bool,
}

impl Default for GroundTruthReadsBuilder {
    fn default() -> Self {
        Self {
            outputFlowLength: 0,
            haplotypeOutputPaddingSize: 8,
            fillSoftclippedReads: false,
            fillTrimmedReads: false,
            fillTrimmedReadsQ: false,
            fillTrimmedReadsZ: false,
        }
    }
}

impl GroundTruthReadsBuilder {
    #[inline]
    fn isStartSoftclipped(front: &CigarElement) -> bool {
        front.getOperator() == CigarOperator::S
    }

    #[inline]
    fn isEndSoftclipped(back: &CigarElement) -> bool {
        back.getOperator() == CigarOperator::S
    }

    fn shouldFillFromHaplotype(&self, read: &SAMRecord, back: &CigarElement) -> HtsResult<bool> {
        if Self::isEndSoftclipped(back) {
            return Ok(self.fillSoftclippedReads);
        }
        // FlowBasedRead.CLIPPING_TAG_NAME. Only the ASCII markers A, Q and Z
        // affect this decision, including when the tag is UTF-8 in a byte array.
        let Some(tm) = read
            .getAttribute("tm")
            .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?
        else {
            return Ok(true);
        };
        let has = |marker: u8| match tm {
            SAMTagValue::String(s) => s.as_bytes().contains(&marker),
            SAMTagValue::Character(c) => *c == u16::from(marker),
            SAMTagValue::ByteArray(s) => (0..s.len()).any(|i| s.get(i) == Some(marker)),
            _ => false,
        };
        Ok(!has(b'A')
            && ((self.fillTrimmedReads || self.fillTrimmedReadsZ) && has(b'Z')
                || (self.fillTrimmedReads || self.fillTrimmedReadsQ) && has(b'Q')))
    }

    /// The reference argument is the dictionary of the ReferenceDataSource
    /// supplying both output windows. This stage never fetches their bases.
    pub fn buildExtendedRef(
        &self,
        scoredHaplotype: &mut ScoredHaplotype<'_>,
        reference: &SAMSequenceDictionary,
        loc: &SimpleInterval,
        read: &SAMRecord,
    ) -> HtsResult<()> {
        let reverse = read.getReadNegativeStrandFlag();
        let cigar = read.getCigar().map_err(sam_error)?;
        let (Some(first), Some(last)) = (cigar.getFirstCigarElement(), cigar.getLastCigarElement())
        else {
            return Err(Failure(3, "java.lang.NullPointerException".into()));
        };
        let (front, back) = if reverse {
            (last, first)
        } else {
            (first, last)
        };
        let mut extendStart = 0i32;
        let mut extendEnd = 0i32;
        let tail = if reverse {
            &mut extendStart
        } else {
            &mut extendEnd
        };
        if self.fillSoftclippedReads && Self::isEndSoftclipped(back) {
            *tail = back.getLength();
        }
        *tail = tail.wrapping_add(self.haplotypeOutputPaddingSize);

        if self.outputFlowLength != 0 && self.shouldFillFromHaplotype(read, back)? {
            // Intentionally end - start, without the inclusive +1.
            let length = loc
                .getEnd()
                .wrapping_add(extendEnd)
                .wrapping_sub(loc.getStart().wrapping_sub(extendStart));
            let delta = self
                .outputFlowLength
                .wrapping_sub(length)
                .max(0)
                .wrapping_add(EXTRA_FILL_FROM_HAPLOTYPE);
            if reverse {
                extendStart = extendStart.wrapping_add(delta);
            } else {
                extendEnd = extendEnd.wrapping_add(delta);
            }
        }

        let skipped = scoredHaplotype
            .referenceInterval
            .size()
            .wrapping_sub(scoredHaplotype.haplotypeLocation.size());
        let head = if reverse {
            &mut extendEnd
        } else {
            &mut extendStart
        };
        *head = head.wrapping_sub(skipped);

        let contig = loc.getContig();
        let seq = reference
            .getSequence(contig)
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let window = |left, right| {
            SimpleInterval::new(
                Some(contig),
                loc.getStart().wrapping_sub(left).max(seq.getStart()),
                loc.getEnd().wrapping_add(right).min(seq.getEnd()),
            )
            .map_err(|e| Failure(3, e.to_string()))
        };
        if Self::isStartSoftclipped(front) {
            scoredHaplotype.clippedRef = Some(window(extendStart, extendEnd)?);
            if reverse {
                extendEnd = extendEnd.wrapping_add(front.getLength());
            } else {
                extendStart = extendStart.wrapping_add(front.getLength());
            }
        }
        scoredHaplotype.unclippedRef = Some(window(extendStart, extendEnd)?);
        Ok(())
    }
}

use crate::{
    ancestral_contig_location_translator::AncestralContigLocationTranslator,
    compare_matrix::fixedDigits,
    flow_based_argument_collection_native::{doubleArg, integerArg, FlowBasedArgumentCollection},
    flow_based_key_codec::baseArrayToKey,
    flow_based_read_native::FlowBasedRead,
    flow_based_read_utils_native::{getReadGroupInfo, ReadGroupInfo},
    flow_feature_mapper::FlowFeatureMapper,
    ground_truth_scorer::Csv,
    likelihood_engine_argument_collection_native::LikelihoodEngineArgumentCollection,
    location_translation_exception::TranslationError,
    main_program::ToolUsage,
    queryname_sam::{exception, run_cli_with_usage, scalarGATKPath},
    read_walker_native::sam::{sam_specs, ReadToolOptions},
    reference_context_native::ReferenceContext,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::{Log, LogLevel, SequenceUtil},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::{lang::double, util::random::Random};
use std::{
    borrow::Cow,
    collections::HashMap,
    ffi::OsString,
    fmt::Write as _,
    process::ExitCode,
    time::{SystemTime, UNIX_EPOCH},
};

const GATK_ERROR: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
const DEFAULT_FILL_VALUE: i32 = -65;
const NONREF_FILL_VALUE: i32 = -80;
const UNKNOWN_FILL_VALUE: i32 = -85;
const SOFTCLIP_FILL_VALUE: i32 = -83;

/// Tool settings and state live for a single traversal. Retain the read group
/// cache and the flow matrix capacity, never records from previous calls.
struct Traversal {
    settings: Settings,
    includeSuppAlign: bool,
    discardNonPolytSoftclippedReads: bool,
    falseSnpCompensation: bool,
    noOutput: bool,
    debugMode: bool,
    warn: bool,
    prependSequence: String,
    appendSequence: String,
    random: Random,
    outputReadsCount: i32,
    locationTranslationErrors: u64,
    maternalReference: ReferenceContext,
    paternalReference: ReferenceContext,
    reference: Option<ReferenceContext>,
    locationTranslator: Option<AncestralContigLocationTranslator>,
    groups: HashMap<String, ReadGroupInfo>,
    flowRead: FlowBasedRead,
    outputCsv: Csv,
    line: String,
}

fn input(path: &str) -> HtsResult<HtsPath> {
    HtsPath::new(path).map_err(|e| Failure(2, e.to_string()))
}

fn source(path: &str) -> HtsResult<ReferenceContext> {
    let path = input(path)?;
    ReferenceContext::new(path.toPath().map_err(|e| Failure(2, e.to_string()))?)
}

impl GroundTruthReadsBuilder {
    pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
        let mut extra = vec![
            Spec::new("maternal-ref", "", false, false).taggable(),
            Spec::new("paternal-ref", "", false, false).taggable(),
            Spec::new("ancestral-translators-base-path", "", false, false).taggable(),
            Spec::new("output-csv", "", false, false).taggable(),
            Spec::new("subsampling-ratio", "", false, false),
            Spec::new("max-output-reads", "", false, false),
            Spec::new("output-flow-length", "", false, false),
            Spec::new("prepend-sequence", "", false, false),
            Spec::new("append-sequence", "", false, false),
            Spec::new("min-mq", "", false, false),
            Spec::new("max-rq", "", false, false),
            Spec::new("include-supp-align", "", true, false),
            Spec::new("min-haplotype-score", "", false, false),
            Spec::new("min-haplotype-score-delta", "", false, false),
            Spec::new("haplotype-output-padding-size", "", false, false),
            Spec::new("discard-non-polyt-softclipped-reads", "", true, false),
            Spec::new("fill-trimmed-reads-Q", "", true, false),
            Spec::new("fill-trimmed-reads-Z", "", true, false),
            Spec::new("fill-trimmed-reads", "", true, false),
            Spec::new("fill-softclipped-reads", "", true, false),
            Spec::new("false-snp-compensation", "", true, false),
            Spec::new("gt-debug", "", true, false),
            Spec::new("gt-no-output", "", true, false),
        ];
        extra.extend_from_slice(LikelihoodEngineArgumentCollection::ARGUMENTS);
        extra.extend_from_slice(ReadToolOptions::ARGUMENTS);
        extra.extend(
            FlowBasedArgumentCollection::ARGUMENTS
                .iter()
                .map(|(spec, _)| *spec),
        );
        let mut specs = sam_specs(false, &extra);
        specs.retain(|s| s.name != "output");
        for s in &mut specs {
            if s.name == "input" {
                s.required = false;
            }
            if matches!(s.name, "input" | "reference" | "read-index" | "tmp-dir") {
                *s = s.taggable();
            }
        }
        let usage = ToolUsage::GroundTruthReadsBuilder;
        run_cli_with_usage(
            args,
            &specs,
            crate::gkl_bgzf::Level::Writer,
            Some(usage),
            |args| {
                for warning in &args.warnings {
                    crate::gatk_annotation_plugin_native::warning(
                        "NamedArgumentDefinition",
                        format_args!("{warning}"),
                    );
                }
                let bind = || {
                    let options = Self::parse(args)?;
                    let reads = ReadToolOptions::bind(args)?;
                    Ok((options, reads))
                };
                let (options, reads) =
                    bind().inspect_err(|err| ReadToolOptions::binding_error(args, usage, err))?;
                for name in [
                    "maternal-ref",
                    "paternal-ref",
                    "ancestral-translators-base-path",
                    "output-csv",
                    "input",
                ] {
                    if !args.has(name) {
                        let error = Failure(
                            1,
                            format!("Argument {name} was missing: Argument '{name}' is required"),
                        );
                        usage.print_read_interval_error_usage(args, &error);
                        return Err(error);
                    }
                }
                let level = match args.get("verbosity").unwrap_or("INFO") {
                    "null" => return Err(Failure(3, "java.lang.NullPointerException".into())),
                    value => LogLevel::valueOf(value).map_err(|_| {
                        usage.print_parse_error_usage();
                        Failure(1, format!("Argument verbosity has a bad value: {value}. '{value}' is not a valid value for LogLevel. Allowed values are Possible values: {{ERROR, WARNING, INFO, DEBUG}} "))
                    })?,
                };
                Ok((options, level, reads))
            },
            |args, _, (options, level, reads)| {
                Log::withLogLevel(level, || {
                    if Log::isEnabled(LogLevel::WARNING) {
                        use crate::tool_status::{warnOnToolStatus, ToolStatus};
                        warnOnToolStatus("GroundTruthReadsBuilder", ToolStatus::Experimental);
                    }
                    reads.open(args, usage)?.traverse_partial(
                        args,
                        |_| Traversal::onTraversalStart(args, options),
                        |_| Ok(()),
                        Traversal::apply,
                        Traversal::closeTool,
                        Traversal::shouldExitEarly,
                    )
                })
            },
        )
    }

    fn parse(args: &ParsedArguments<'_>) -> HtsResult<Settings> {
        let flag = |name| args.get(name) == Some("true");
        let likelihood = LikelihoodEngineArgumentCollection::parse(args)?;
        Ok(Settings {
            likelihood,
            options: Self {
                outputFlowLength: integerArg(args, "output-flow-length", 0)?,
                haplotypeOutputPaddingSize: integerArg(args, "haplotype-output-padding-size", 8)?,
                fillSoftclippedReads: flag("fill-softclipped-reads"),
                fillTrimmedReads: flag("fill-trimmed-reads"),
                fillTrimmedReadsQ: flag("fill-trimmed-reads-Q"),
                fillTrimmedReadsZ: flag("fill-trimmed-reads-Z"),
            },
            fbargs: FlowBasedArgumentCollection::parse(args)?,
            minMappingQuality: doubleArg(args, "min-mq", 0.)?,
            maxReadQuality: doubleArg(args, "max-rq", 0.)?,
            minHaplotypeScore: doubleArg(args, "min-haplotype-score", 0.)?,
            minHaplotypeScoreDelta: doubleArg(args, "min-haplotype-score-delta", 0.)?,
            subsamplingRatio: doubleArg(args, "subsampling-ratio", 1.)?,
            maxOutputReads: integerArg(args, "max-output-reads", 20_000_000)?,
        })
    }
}

struct Settings {
    likelihood: LikelihoodEngineArgumentCollection,
    options: GroundTruthReadsBuilder,
    fbargs: FlowBasedArgumentCollection,
    minMappingQuality: f64,
    maxReadQuality: f64,
    minHaplotypeScore: f64,
    minHaplotypeScoreDelta: f64,
    subsamplingRatio: f64,
    maxOutputReads: i32,
}

impl Traversal {
    fn onTraversalStart(args: &ParsedArguments<'_>, settings: Settings) -> HtsResult<Self> {
        let flag = |name| args.get(name) == Some("true");
        let required = |key, field: &str| {
            scalarGATKPath(args, key).ok_or_else(|| {
            exception("java.lang.NullPointerException",
                format!(r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "this.{field}" is null"#))
        })
        };
        let maternalReference = source(required("maternal-ref", "maternalRefPath")?)?;
        let paternalReference = source(required("paternal-ref", "paternalRefPath")?)?;
        // The translator accesses its base path only on the first lookup.
        let locationTranslator = scalarGATKPath(args, "ancestral-translators-base-path")
            .map(input)
            .transpose()?
            .map(AncestralContigLocationTranslator::new);
        Self::check_engine(args, &settings.likelihood)?;
        let reference = scalarGATKPath(args, "reference").map(source).transpose()?;
        let path = input(required("output-csv", "outputCsvPath")?)?;
        let local = path.toPath().map_err(|e| Failure(2, e.to_string()))?;
        let mut outputCsv =
            Csv::new(local.to_str().ok_or("Invalid output path")?).map_err(|_| {
                exception(
                    "java.lang.RuntimeException",
                    format!(
                        "Could not open output stream for {} (as URI {})",
                        path.getRawInputString(),
                        path.getURIString()
                    ),
                )
            })?;
        Self::emitCsvHeaders(&mut outputCsv)?;
        // Java creates a private, unseeded java.util.Random for each tool.
        let time = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default();
        Ok(Self {
            settings,
            maternalReference,
            paternalReference,
            reference,
            locationTranslator,
            outputCsv,
            random: Random::new(time.as_nanos() as i64),
            includeSuppAlign: flag("include-supp-align"),
            discardNonPolytSoftclippedReads: flag("discard-non-polyt-softclipped-reads"),
            falseSnpCompensation: flag("false-snp-compensation"),
            noOutput: flag("gt-no-output"),
            debugMode: flag("gt-debug") && Log::isEnabled(LogLevel::INFO),
            warn: !matches!(args.get("verbosity"), Some("ERROR" | "OFF")),
            prependSequence: args
                .get("prepend-sequence")
                .filter(|v| *v != "null")
                .unwrap_or_default()
                .to_owned(),
            appendSequence: args
                .get("append-sequence")
                .filter(|v| *v != "null")
                .unwrap_or_default()
                .to_owned(),
            outputReadsCount: 0,
            locationTranslationErrors: 0,
            groups: HashMap::new(),
            flowRead: FlowBasedRead::default(),
            line: String::new(),
        })
    }

    // AssemblyBasedCallerUtils creates the selected engine before the walker
    // rejects non-flow aligners. Preserve constructor errors and the opening
    // of PairHMM's optional debug stream without allocating scoring matrices.
    fn check_engine(
        args: &ParsedArguments<'_>,
        likelihood: &LikelihoodEngineArgumentCollection,
    ) -> HtsResult<()> {
        let engine = args
            .get("likelihood-calculation-engine")
            .unwrap_or("PairHMM");
        match engine {
            "FlowBased" => return Ok(()),
            "null" => {
                return Err(exception(
                    "java.lang.NullPointerException",
                    r#"Cannot invoke "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReadLikelihoodCalculationEngine$Implementation.ordinal()" because "implementation" is null"#,
                ))
            }
            _ => {}
        }
        if args.get("dont-use-dragstr-pair-hmm-scores") != Some("true") {
            if let Some(raw) = scalarGATKPath(args, "dragstr-params-path") {
                let path = input(raw)?;
                let file = path.toPath().map_err(|e| Failure(2, e.to_string()))?;
                crate::dragstr_param_utils_native::parse(Some(
                    file.to_str().ok_or("Invalid input path")?,
                ))?;
            }
        }
        if engine == "PairHMM" {
            for (invalid, reason) in [
                (
                    args.get("pair-hmm-implementation") == Some("null"),
                    "hmmType is null",
                ),
                (likelihood.pcrErrorModel.is_none(), "pcrErrorModel is null"),
                (
                    likelihood.gcpHMM < 0,
                    "gap continuation penalty must be non-negative",
                ),
            ] {
                if invalid {
                    return Err(exception("java.lang.IllegalArgumentException", reason));
                }
            }
            if let Some(raw) = scalarGATKPath(args, "pair-hmm-results-file") {
                // At this point the writer is opened, but its buffered header
                // has not been flushed when the engine type is rejected.
                let path = input(raw)?;
                path.getOutputStream()
                    .map_err(|e| exception(e.className(), e.getMessage()))?;
            }
        } else if likelihood.pcrErrorModel.is_none() {
            return Err(exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PairHMMLikelihoodCalculationEngine$PCRErrorModel.hasRateFactor()" because "this.pcrErrorModel" is null"#,
            ));
        }
        Err(exception(
            GATK_ERROR,
            "must use a flow based likelihood calculation engine",
        ))
    }

    fn shouldExitEarly(&self, _read: &SAMRecord) -> bool {
        self.settings.maxOutputReads != 0 && self.outputReadsCount >= self.settings.maxOutputReads
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        if self.warn && self.locationTranslationErrors != 0 {
            eprintln!(
                "WARN  GroundTruthReadsBuilder - {} location translation errors detected",
                self.locationTranslationErrors
            );
        }
        self.outputCsv.close()
    }

    fn apply(&mut self, read: SAMRecord) -> HtsResult<()> {
        let cfg = &self.settings;
        if cfg.minMappingQuality != 0.
            && f64::from(read.getMappingQuality()) < cfg.minMappingQuality
            || !self.includeSuppAlign && read.getSupplementaryAlignmentFlag()
        {
            return Ok(());
        }
        let bases = read.getReadBases().unwrap_or_default();
        let cigar = read.getCigar().map_err(sam_error)?;
        let elements = cigar.getCigarElements();
        let first = elements.first().ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        let last = elements.last().unwrap();
        let reverse = read.getReadNegativeStrandFlag();
        let (front, back) = if reverse {
            (last, first)
        } else {
            (first, last)
        };
        let endClip = GroundTruthReadsBuilder::isEndSoftclipped(back);
        if self.discardNonPolytSoftclippedReads
            && endClip
            && !Self::isEndPolyTSoftclipped(bases, front.getLength() as usize, reverse)
        {
            return Ok(());
        }
        if cfg.subsamplingRatio < 1. && self.random.nextDouble() > cfg.subsamplingRatio {
            return Ok(());
        }
        let info = getReadGroupInfo(
            &mut self.groups,
            &read,
            cfg.fbargs.flowMatrixMods.as_deref(),
        )?;
        self.flowRead.readFullFlowMatrix(&read, info, &cfg.fbargs)?;
        if cfg.maxReadQuality != 0.
            && Self::getFlowBasedReadQuality(&self.flowRead, info.maxClass) > cfg.maxReadQuality
        {
            return Ok(());
        }
        let translator = self.locationTranslator.as_mut().ok_or_else(|| exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getURIString()" because "this.basePath" is null"#,
        ))?;
        let (m, p) = match translator.translateRead(&read) {
            Ok(pair) => pair,
            Err(TranslationError::Location(error)) => {
                if self.warn {
                    eprintln!(
                        "WARN  GroundTruthReadsBuilder - location translation exception: {}",
                        error.getMessage()
                    );
                }
                self.locationTranslationErrors += 1;
                return Ok(());
            }
            Err(TranslationError::Other(error)) => return Err(error),
        };
        let readSequence = reverseComplement(bases, reverse);
        let clip = |e: &CigarElement| {
            if e.getOperator() == CigarOperator::S {
                e.getLength() as usize
            } else {
                0
            }
        };
        let unsoft = readSequence
            .get(clip(front)..bases.len().saturating_sub(clip(back)))
            .ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "Invalid clipping interval",
                )
            })?;
        let reference = self.reference.as_mut().ok_or_else(|| {
            exception(
                "java.lang.IllegalArgumentException",
                "Null alleles are not supported",
            )
        })?;
        let prepare = |src: &mut ReferenceContext, loc: &SimpleInterval| -> HtsResult<_> {
            let seq = src.getBases(loc.getContig(), loc.getStart(), loc.getEnd())?;
            // Only the opt-in diagnostics need the complete unoriented reference.
            let debugRef = self.debugMode.then(|| seq.to_vec());
            let mut seq = seq.into_owned();
            if reverse {
                SequenceUtil::reverseComplementInPlace(&mut seq);
            }
            let skip = if self.falseSnpCompensation {
                detectFalseSNP(&seq, unsoft)?
            } else {
                0
            };
            let start = loc.getStart() + if reverse { 0 } else { skip as i32 };
            let end = loc.getEnd() - if reverse { skip as i32 } else { 0 };
            let location = SimpleInterval::new(Some(loc.getContig()), start, end)
                .map_err(|e| Failure(3, e.to_string()))?;
            Ok((location, seq, skip, debugRef))
        };
        let (mloc, mseq, mskip, mref) = prepare(&mut self.maternalReference, &m)?;
        let (ploc, pseq, pskip, pref) = prepare(&mut self.paternalReference, &p)?;
        let mbases = &mseq[mskip..];
        let pbases = &pseq[pskip..];
        let (mut maternal, mut paternal) = (
            ScoredHaplotype::new(&m, &mloc),
            ScoredHaplotype::new(&p, &ploc),
        );
        cfg.options.buildExtendedRef(
            &mut maternal,
            self.maternalReference.getSequenceDictionary()?,
            &m,
            &read,
        )?;
        cfg.options.buildExtendedRef(
            &mut paternal,
            self.paternalReference.getSequenceDictionary()?,
            &p,
            &read,
        )?;
        let start = read.getAlignmentStart();
        let end = read.getAlignmentEnd().map_err(sam_error)?;
        let referenceBases = reference.getBases(read.getReferenceName(), start, end)?;
        let original = reverseComplement(&referenceBases, reverse);
        let skip = if self.falseSnpCompensation {
            detectFalseSNP(&original, unsoft)?
        } else {
            0
        };
        let score =
            |key: &[i32]| scoreReadAgainstHaplotype(&self.flowRead, key, &info.flowOrder, reverse);
        let refScore = {
            let hap = &original[skip..];
            let key = baseArrayToKey(hap, &info.flowOrder)?;
            let score = score(&key)?;
            if self.debugMode {
                let readKey = self.flowRead.key.as_slice();
                let readKey = if reverse {
                    // applyAlignment removes terminal zero flows from the flipped key.
                    let first = readKey.iter().position(|&k| k != 0).unwrap_or(0);
                    let end = readKey.iter().rposition(|&k| k != 0).map_or(0, |i| i + 1);
                    Cow::Owned(
                        readKey[first..end]
                            .iter()
                            .rev()
                            .copied()
                            .collect::<Vec<_>>(),
                    )
                } else {
                    Cow::Borrowed(readKey)
                };
                let name = read.getReadName().unwrap_or("null");
                let contig = read.getReferenceName();
                infoLog(format_args!("flowRead: {name} {contig}:{start}-{end}"));
                infoLog(format_args!(
                    "flowHaplotype: {}",
                    String::from_utf8_lossy(hap)
                ));
                infoLog(format_args!("flowRead.key:      {readKey:?}"));
                infoLog(format_args!("flowHaplotype.key: {key:?}"));
                infoLog(format_args!(
                    "scoreReadAgainstReference: score: {}",
                    double::toString(score)
                ));
            }
            score
        };
        let sameOrScore = |s: &[u8]| {
            if s == original.as_ref() {
                Ok(refScore)
            } else {
                score(&baseArrayToKey(s, &info.flowOrder)?)
            }
        };
        let mScore = sameOrScore(mbases)?;
        let pScore = sameOrScore(pbases)?;
        if let (Some(mref), Some(pref)) = (mref, pref) {
            let name = read.getReadName().unwrap_or("null");
            let contig = read.getReferenceName();
            let cigar = read.getCigarString().unwrap_or("*");
            infoLog(format_args!("read: {name} {cigar} {}", read.getFlags()));
            infoLog(format_args!(
                "read:          {contig}:{start}-{end} {}",
                String::from_utf8_lossy(bases)
            ));
            infoLog(format_args!(
                "ref:           {contig}:{start}-{end} {}",
                String::from_utf8_lossy(&referenceBases)
            ));
            infoLog(format_args!("mRef: {m} {}", String::from_utf8_lossy(&mref)));
            infoLog(format_args!("pRef: {p} {}", String::from_utf8_lossy(&pref)));
            infoLog(format_args!(
                "pmDiff:                                 {}",
                debugBinDiff(&mref, &pref)
            ));
            infoLog(format_args!(
                "mHap: {} {}",
                double::toString(mScore),
                String::from_utf8_lossy(mbases)
            ));
            infoLog(format_args!(
                "pHap: {} {}",
                double::toString(pScore),
                String::from_utf8_lossy(pbases)
            ));
        }
        if cfg.minHaplotypeScore != 0. && mScore.min(pScore) > cfg.minHaplotypeScore
            || cfg.minHaplotypeScoreDelta != 0.
                && (mScore - pScore).abs() > cfg.minHaplotypeScoreDelta
        {
            return Ok(());
        }
        self.outputReadsCount = self.outputReadsCount.wrapping_add(1);
        let tm = clippingTag(&read)?;
        let fill = if endClip {
            SOFTCLIP_FILL_VALUE
        } else if tm.contains('Q') || tm.contains('Z') {
            if tm.contains('A') {
                UNKNOWN_FILL_VALUE
            } else {
                NONREF_FILL_VALUE
            }
        } else {
            DEFAULT_FILL_VALUE
        };
        let order = if reverse {
            Cow::Owned(SequenceUtil::reverseComplement(&info.flowOrder))
        } else {
            Cow::Borrowed(info.flowOrder.as_str())
        };
        let paternal = Output::new(
            &mut self.paternalReference,
            &paternal,
            &order,
            fill,
            reverse,
            &cfg.options,
        )?;
        let maternal = Output::new(
            &mut self.maternalReference,
            &maternal,
            &order,
            fill,
            reverse,
            &cfg.options,
        )?;
        let best = if pScore > mScore {
            &paternal
        } else {
            &maternal
        };
        let consensus = buildConsensusKey(&paternal.key, &maternal.key);
        let bestKey = if paternal.sequence == maternal.sequence {
            &consensus
        } else {
            &best.key
        };
        let line = &mut self.line;
        line.clear();
        write!(
            line,
            "{},{},{start},{end},{},{},{},",
            read.getReadName().unwrap_or("null"),
            read.getReferenceName(),
            fixedDigits(pScore, 6),
            fixedDigits(mScore, 6),
            fixedDigits(refScore, 6)
        )
        .unwrap();
        let key = &self.flowRead.key;
        let orientedKey = if reverse {
            Cow::Owned(key.iter().rev().copied().collect::<Vec<_>>())
        } else {
            Cow::Borrowed(key.as_slice())
        };
        let offset = prefixZeros(&readSequence, order.as_bytes(), order.len())?;
        let startKey = orientedKey
            .iter()
            .position(|&v| v != 0)
            .unwrap_or(orientedKey.len());
        flowKeyAsCsvString(line, &orientedKey[startKey..], offset);
        line.push(',');
        flowKeyAsCsvString(line, bestKey, 0);
        line.push(',');
        flowKeyAsCsvString(line, &consensus, 0);
        write!(
            line,
            ",{tm},{},{},{},{},",
            read.getMappingQuality(),
            read.getFlags(),
            read.getCigarString().unwrap_or("*"),
            String::from_utf8_lossy(&readSequence)
        )
        .unwrap();
        for hap in [&paternal, &maternal, best] {
            write!(
                line,
                "{}{}{},",
                self.prependSequence,
                String::from_utf8_lossy(&hap.sequence),
                self.appendSequence
            )
            .unwrap();
        }
        write!(
            line,
            "{},{},{},{}",
            read.getUnclippedStart().map_err(sam_error)?,
            read.getUnclippedEnd().map_err(sam_error)?,
            p,
            m
        )
        .unwrap();
        if !self.noOutput {
            self.outputCsv.writeLine(line)?;
        }
        Ok(())
    }

    fn isEndPolyTSoftclipped(bases: &[u8], length: usize, reverse: bool) -> bool {
        if reverse {
            bases.iter().rev().take(length).all(|&b| b == b'A')
        } else {
            bases.iter().take(length).all(|&b| b == b'T')
        }
    }

    fn getFlowBasedReadQuality(read: &FlowBasedRead, max: usize) -> f64 {
        let full = read.asUnclipped();
        (0..read.key.len())
            .map(|i| full.getProb(i, max))
            .fold(0., |a, b| a + b)
    }

    fn emitCsvHeaders(out: &mut Csv) -> HtsResult<()> {
        out.writeLine("ReadName,ReadChrom,ReadStart,ReadEnd,PaternalHaplotypeScore,MaternalHaplotypeScore,RefHaplotypeScore,ReadKey,BestHaplotypeKey,ConsensusHaplotypeKey,tm,mapq,flags,ReadCigar,ReadSequence,PaternalHaplotypeSequence,MaternalHaplotypeSequence,BestHaplotypeSequence,ReadUnclippedStart,ReadUnclippedEnd,PaternalHaplotypeInterval,MaternalHaplotypeInterval")
    }
}

fn reverseComplement(bases: &[u8], reverse: bool) -> Cow<'_, [u8]> {
    if !reverse {
        return Cow::Borrowed(bases);
    }
    let mut seq = bases.to_vec();
    SequenceUtil::reverseComplementInPlace(&mut seq);
    Cow::Owned(seq)
}
fn clippingTag(read: &SAMRecord) -> HtsResult<Cow<'_, str>> {
    match read
        .getAttribute("tm")
        .map_err(|e| exception(e.className(), e))?
    {
        None => Ok(Cow::Borrowed("")),
        Some(SAMTagValue::String(s)) => Ok(Cow::Borrowed(s.as_str())),
        Some(SAMTagValue::Character(c)) => Ok(Cow::Owned(String::from_utf16_lossy(&[*c]))),
        Some(SAMTagValue::ByteArray(bytes)) => Ok(Cow::Owned(
            String::from_utf8_lossy(&bytes.toVec()).into_owned(),
        )),
        Some(_) => Err(Failure(69, "Unsupported non-string clipping tag".into())),
    }
}
fn outOfBounds(index: usize, length: usize) -> Failure {
    exception(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}
fn detectFalseSNP(hap: &[u8], read: &[u8]) -> HtsResult<usize> {
    if hap.is_empty() || read.is_empty() {
        return Err(outOfBounds(0, 0));
    }
    if hap[0] == read[0] {
        return Ok(0);
    }
    let run = read.iter().take_while(|&&base| base == read[0]).count();
    for skip in 1..=5 {
        if skip + 5 > hap.len() || (skip + 1).max(5) > read.len() || skip + 1 > run {
            break;
        }
        let mut equal = true;
        for i in skip..skip + 5 {
            if *read.get(i).ok_or_else(|| outOfBounds(i, read.len()))? != hap[i] {
                equal = false;
                break;
            }
        }
        if equal {
            return Ok(skip);
        }
    }
    Ok(0)
}
fn infoLog(message: std::fmt::Arguments<'_>) {
    eprintln!("INFO  GroundTruthReadsBuilder - {message}");
}

fn debugBinDiff(a: &[u8], b: &[u8]) -> String {
    a.iter()
        .zip(b)
        .map(|(x, y)| if x == y { '_' } else { '1' })
        .collect()
}

fn scoreReadAgainstHaplotype(
    read: &FlowBasedRead,
    key: &[i32],
    order: &str,
    reverse: bool,
) -> HtsResult<f64> {
    let matrix = read.asUnclipped();
    if !reverse {
        return Ok(FlowFeatureMapper::computeLikelihoodLocal(
            &matrix,
            key,
            key.len(),
            order.as_bytes(),
        ));
    }
    // applyAlignment reverses synthesis columns, then discards leading and
    // trailing zero runs. Use indices into the original full matrix.
    let first = read
        .key
        .iter()
        .position(|&n| n != 0)
        .ok_or_else(|| outOfBounds(0, 0))?;
    let last = read.key.iter().rposition(|&n| n != 0).unwrap();
    let mut flow = [order.as_bytes()[last % order.len()]];
    SequenceUtil::reverseComplementInPlace(&mut flow);
    Ok(FlowFeatureMapper::computeLikelihoodLocalFlows(
        &matrix,
        key,
        key.len(),
        order.as_bytes(),
        flow[0],
        (first..=last).rev(),
    ))
}
fn prefixZeros(bases: &[u8], order: &[u8], flows: usize) -> HtsResult<usize> {
    let first = *bases.first().ok_or_else(|| outOfBounds(0, 0))?;
    if first == b'T' || first == b'N' {
        return Ok(0);
    }
    let t = order
        .iter()
        .take(flows)
        .position(|&b| b == b'T')
        .ok_or_else(|| outOfBounds(flows, flows))?;
    (0..flows)
        .find(|&i| order[((t + i) % flows) % order.len()] == first)
        .ok_or_else(|| outOfBounds(flows, flows))
}
fn buildHaplotypeKey(bases: &[u8], order: &str) -> HtsResult<Vec<i32>> {
    let mut key = baseArrayToKey(bases, order)?;
    let zeros = prefixZeros(bases, order.as_bytes(), key.len())?;
    let first = key
        .iter()
        .position(|&n| n != 0)
        .ok_or_else(|| outOfBounds(0, 0))?;
    if zeros < first {
        key.drain(..first - zeros);
    } else if zeros > first {
        let n = key.len();
        key.resize(n + zeros - first, 0);
        key.copy_within(first..n, zeros);
        key[..zeros].fill(0);
    }
    Ok(key)
}

struct Output {
    sequence: Vec<u8>,
    key: Vec<i32>,
}

impl Output {
    fn new(
        reference: &mut ReferenceContext,
        hap: &ScoredHaplotype<'_>,
        order: &str,
        fill: i32,
        reverse: bool,
        options: &GroundTruthReadsBuilder,
    ) -> HtsResult<Self> {
        let clipped = if let Some(c) = &hap.clippedRef {
            let clipped = reference.getBases(c.getContig(), c.getStart(), c.getEnd())?;
            Some(buildHaplotypeKey(&reverseComplement(&clipped, reverse), order)?.len())
        } else {
            None
        };
        let u = hap
            .unclippedRef
            .as_ref()
            .ok_or("Missing unclipped interval")?;
        let bases = reference.getBases(u.getContig(), u.getStart(), u.getEnd())?;
        let seq = reverseComplement(&bases, reverse);
        let mut key = buildHaplotypeKey(&seq, order)?;
        let front = clipped.map_or(0, |len| key.len().saturating_sub(len));
        if options.outputFlowLength != 0 {
            let len = usize::try_from(options.outputFlowLength).map_err(|_| {
                exception(
                    "java.lang.NegativeArraySizeException",
                    options.outputFlowLength.to_string(),
                )
            })?;
            if len > key.len() {
                key.try_reserve(len - key.len())
                    .map_err(|_| exception("java.lang.OutOfMemoryError", "Java heap space"))?;
            }
            key.resize(len, fill);
        }
        let numBases = key
            .iter()
            .filter(|&&n| n > 0)
            .map(|&n| n as usize)
            .sum::<usize>();
        let sequence = seq
            .get(..numBases)
            .ok_or_else(|| outOfBounds(numBases, seq.len()))?
            .to_vec();
        if !options.fillSoftclippedReads {
            let n = front.min(key.len());
            key[..n].fill(SOFTCLIP_FILL_VALUE);
        }
        Ok(Self { sequence, key })
    }
}

fn buildConsensusKey(a: &[i32], b: &[i32]) -> Vec<i32> {
    a.iter()
        .zip(b)
        .map(|(&x, &y)| if x == y { x } else { -72 })
        .collect()
}

fn flowKeyAsCsvString(out: &mut String, key: &[i32], zeros: usize) {
    out.push('"');
    for _ in 0..zeros {
        out.push_str("0,");
    }
    for (i, v) in key.iter().enumerate() {
        if i != 0 {
            out.push(',');
        }
        write!(out, "{v}").unwrap();
    }
    out.push('"');
}

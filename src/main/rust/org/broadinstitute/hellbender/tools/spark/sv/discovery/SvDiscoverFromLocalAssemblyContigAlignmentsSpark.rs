//! Local classification of assembly contigs and optional diagnostic BAM files.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gkl_bgzf::SAMJDK_COMPRESSION_LEVEL,
    queryname_sam::{exception, sam_error, writer_error},
    sv_annotation_utils::getSampleId,
    sv_assembly_contig_alignments_rdd_processor::createOptimalCoverageAlignmentSetsForContigs,
    sv_fine_tuned_alignments::{
        AlignmentSignatureBasicType as Signature, AssemblyContigWithFineTunedAlignments as Contig,
        ReasonForAlignmentClassificationFailure as Reason,
    },
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMFileHeader, SAMFileWriterFactory, SAMRecord, SortOrder},
};
use rupicard_jdk::java::util::linked_hash_set::LinkedHashSet;
use std::{collections::HashMap, path::Path, sync::Arc};

pub const SIMPLE_CHIMERA_VCF_FILE_NAME: &str = "NonComplex.vcf";
pub const COMPLEX_CHIMERA_VCF_FILE_NAME: &str = "Complex.vcf";
pub const REINTERPRETED_1_SEG_CALL_VCF_FILE_NAME: &str = "cpx_reinterpreted_simple_1_seg.vcf";
pub const REINTERPRETED_MULTI_SEG_CALL_VCF_FILE_NAME: &str =
    "cpx_reinterpreted_simple_multi_seg.vcf";
pub const MERGED_VCF_FILE_NAME: &str = "merged_simple.vcf";

pub fn getOutputPrefix(outputPrefix: &str, header: &SAMFileHeader) -> HtsResult<String> {
    // Paths.get("") in Java refers to the working directory.
    let path = Path::new(if outputPrefix.is_empty() {
        "."
    } else {
        outputPrefix
    });
    let separator = if path.exists() {
        if !path.is_dir() {
            return Err(Failure(
                2,
                format!(
                    "Provided prefix for output is pointing to an existing file: {outputPrefix}"
                ),
            ));
        }
        "/"
    } else {
        "_"
    };
    let separator = if outputPrefix.ends_with('/') {
        ""
    } else {
        separator
    };
    let sample = getSampleId(header)?.unwrap_or("null");
    Ok(format!("{outputPrefix}{separator}{sample}_"))
}

pub struct AssemblyContigsClassifiedByAlignmentSignatures {
    unknown: Vec<Contig>,
    simple: Vec<Contig>,
    complex: Vec<Contig>,
}

impl AssemblyContigsClassifiedByAlignmentSignatures {
    pub fn new(contigs: Vec<Contig>) -> Self {
        let mut out = Self {
            unknown: Vec::new(),
            simple: Vec::new(),
            complex: Vec::new(),
        };
        // Each contig has one signature, so partition in one stable pass.
        for contig in contigs {
            match contig.getAlignmentSignatureBasicType() {
                Signature::UNKNOWN => out.unknown.push(contig),
                Signature::SIMPLE_CHIMERA => out.simple.push(contig),
                Signature::COMPLEX => out.complex.push(contig),
                Signature::NORMAL => (),
            }
        }
        out
    }
    pub fn getContigsWithSignatureClassifiedAsUnknown(&self) -> &[Contig] {
        &self.unknown
    }
    pub fn getContigsWithSignatureClassifiedAsSimpleChimera(&self) -> &[Contig] {
        &self.simple
    }
    pub fn getContigsWithSignatureClassifiedAsComplex(&self) -> &[Contig] {
        &self.complex
    }

    /// As in GATK, use the active BGZF configuration. Creating all three
    /// writers, including classes with no records, is part of the output.
    pub fn writeSAMfilesForUnknown(
        &self,
        outputPrefix: &str,
        assemblyRawAlignments: &[SAMRecord],
        header: Arc<SAMFileHeader>,
    ) -> HtsResult<()> {
        let mut reasons = HashMap::new();
        for tig in &self.unknown {
            reasons.insert(
                tig.getContigName(),
                tig.getReasonForAlignmentClassificationFailure()?,
            );
        }
        let mut alignments = Vec::new();
        for read in assemblyRawAlignments {
            let Some(name) = read.tryGetReadName().map_err(sam_error)? else {
                continue;
            };
            if let Some(&reason) = reasons.get(name) {
                alignments.push((name, reason, read));
            }
        }
        // Stable name sort retains the input order of equal-name alignments.
        alignments.sort_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
        let mut writerHeader = header.tryClone().map_err(|e| exception(e.className(), e))?;
        writerHeader.setSortOrder(SortOrder::queryname);
        let writerHeader = Arc::new(writerHeader);
        let mut factory = SAMFileWriterFactory::new();
        factory
            .setCompressionLevel(SAMJDK_COMPRESSION_LEVEL)
            .setCreateIndex(true)
            .setUseAsyncIo(true);
        let create = |reason: Reason| {
            let spec = HtsPath::new(&format!("{outputPrefix}{reason:?}.bam"))
                .map_err(|e| Failure(3, e.to_string()))?;
            let file = spec.toPath().map_err(|e| Failure(3, e.to_string()))?;
            factory
                .makeSAMOrBAMWriter(writerHeader.clone(), true, file)
                .map_err(writer_error)
        };
        let mut ambiguous = create(Reason::AMBIGUOUS)?;
        let mut incomplete = create(Reason::INCOMPLETE)?;
        let mut uninformative = create(Reason::UNINFORMATIVE)?;
        for (_, reason, record) in alignments {
            let writer = match reason {
                Reason::AMBIGUOUS => &mut ambiguous,
                Reason::INCOMPLETE => &mut incomplete,
                Reason::UNINFORMATIVE => &mut uninformative,
            };
            let mut record = record.clone();
            record.setHeaderStrict(header.clone()).map_err(sam_error)?;
            writer.addAlignment(record).map_err(writer_error)?;
        }
        // EnumMap.values closes writers in declaration order.
        incomplete.close().map_err(writer_error)?;
        ambiguous.close().map_err(writer_error)?;
        uninformative.close().map_err(writer_error)
    }
}

pub fn preprocess(
    assemblyRawAlignments: &[SAMRecord],
    canonicalChromosomes: &LinkedHashSet<&str>,
    mut toolLogger: impl FnMut(&str),
) -> HtsResult<AssemblyContigsClassifiedByAlignmentSignatures> {
    let contigs = createOptimalCoverageAlignmentSetsForContigs(
        assemblyRawAlignments,
        canonicalChromosomes,
        0.0,
        &mut toolLogger,
    )?;
    toolLogger(&format!(
        "{} contigs with chimeric alignments potentially giving SV signals.",
        contigs.len()
    ));
    Ok(AssemblyContigsClassifiedByAlignmentSignatures::new(contigs))
}

#[cfg(feature = "gkl-bgzf")]
pub fn preprocessWithMetadata<F>(
    metadata: &crate::sv_discovery_input_metadata::SvDiscoveryInputMetaData<'_, '_, F>,
    assemblyRawAlignments: &[SAMRecord],
) -> HtsResult<AssemblyContigsClassifiedByAlignmentSignatures> {
    preprocessInPartitions(
        metadata,
        assemblyRawAlignments,
        Some(std::thread::available_parallelism().unwrap_or(std::num::NonZeroUsize::MIN)),
    )
}

#[cfg(feature = "gkl-bgzf")]
pub fn preprocessInPartitions<F>(
    metadata: &Metadata<'_, '_, F>,
    assemblyRawAlignments: &[SAMRecord],
    partitions: Option<std::num::NonZeroUsize>,
) -> HtsResult<AssemblyContigsClassifiedByAlignmentSignatures> {
    let log = metadata.getToolLogger();
    let contigs=crate::sv_assembly_contig_alignments_rdd_processor::createOptimalCoverageAlignmentSetsInPartitions(
        assemblyRawAlignments,
        metadata
            .getReferenceData()
            .getCanonicalChromosomesBroadcast(),
        0.0,
        &crate::sv_aligned_contig::DEFAULT_OPERATOR_HASHES,
        partitions,
        |message| {
            if let Some(logger) = log {
                logger(message);
            }
        },
    )?;
    if let Some(logger) = log {
        logger(&format!(
            "{} contigs with chimeric alignments potentially giving SV signals.",
            contigs.len()
        ));
    }
    Ok(AssemblyContigsClassifiedByAlignmentSignatures::new(contigs))
}

pub fn requiresReference() -> bool {
    true
}
pub fn requiresReads() -> bool {
    true
}
pub fn getDefaultReadFilters() -> [fn(&SAMRecord) -> bool; 1] {
    [crate::read_walker_native::mapped]
}

#[cfg(feature = "gkl-bgzf")]
use {
    crate::{
        annotated_variant_producer::filterMergedVariantList,
        reference_multi_spark_source::ReferenceMultiSparkSource,
        structural_variation_discovery_pipeline_spark::broadcastCNVCalls,
        sv_cpx_variant_interpreter,
        sv_discovery_input_metadata::{
            DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
            SvDiscoveryInputMetaData as Metadata,
        },
        sv_segmented_cpx_variant_simple_variant_extractor, sv_simple_novel_adjacency_interpreter,
        sv_vcf_writer::writeVCF,
    },
    ruhtsjdk::htsjdk::variant::{variantcontext::VariantContext, vcf::VCFMetadataLine},
};

/// Options used by this tool in addition to the shared minMQ and
/// minAlignLength fields of the local discovery argument collection.
#[cfg(feature = "gkl-bgzf")]
pub struct DiscoveryOptions<'a> {
    /// Spark defaultPartitioner inherits the alignment RDD's partition count.
    /// Use that count when known. For a local parallelize without an explicit
    /// partition count, default to the available local worker count.
    pub numPartitions: std::num::NonZeroUsize,
    pub truthVCF: Option<&'a str>,
    pub truthIntervalPadding: i32,
    pub assemblyImpreciseEvidenceOverlapUncertainty: i32,
    pub impreciseVariantEvidenceThreshold: i32,
    pub maxCallableImpreciseVariantDeletionSize: i32,
    pub cnvCallsFile: Option<&'a str>,
    pub runInDebugMode: bool,
}
#[cfg(feature = "gkl-bgzf")]
impl Default for DiscoveryOptions<'_> {
    fn default() -> Self {
        Self {
            numPartitions: std::thread::available_parallelism()
                .unwrap_or(std::num::NonZeroUsize::MIN),
            truthVCF: None,
            truthIntervalPadding: 50,
            assemblyImpreciseEvidenceOverlapUncertainty:
                Args::DEFAULT_ASSEMBLED_IMPRECISE_EVIDENCE_OVERLAP_UNCERTAINTY,
            impreciseVariantEvidenceThreshold: Args::DEFAULT_IMPRECISE_VARIANT_EVIDENCE_THRESHOLD,
            maxCallableImpreciseVariantDeletionSize:
                Args::DEFAULT_MAX_CALLABLE_IMPRECISE_DELETION_SIZE,
            cnvCallsFile: None,
            runInDebugMode: false,
        }
    }
}

#[cfg(feature = "gkl-bgzf")]
fn validateParams(args: &Args, options: &DiscoveryOptions<'_>) -> HtsResult<()> {
    for (key, value) in [
        ("minAlignLength", args.minAlignLength),
        (
            "assemblyImpreciseEvidenceOverlapUncertainty",
            options.assemblyImpreciseEvidenceOverlapUncertainty,
        ),
        (
            "impreciseVariantEvidenceThreshold",
            options.impreciseVariantEvidenceThreshold,
        ),
        ("truthIntervalPadding", options.truthIntervalPadding),
        (
            "maxCallableImpreciseVariantDeletionSize",
            options.maxCallableImpreciseVariantDeletionSize,
        ),
    ] {
        if value <= 0 {
            return Err(Failure(
                3,
                format!(
                    "java.lang.IllegalArgumentException: invalid value provided to {key}: {value}"
                ),
            ));
        }
    }
    Ok(())
}

#[cfg(feature = "gkl-bgzf")]
fn writeCalls<F>(
    calls: Vec<VariantContext>,
    name: &str,
    metadata: &Metadata<'_, '_, F>,
    logCounts: bool,
) -> HtsResult<()> {
    let logger = metadata.getToolLogger();
    let mut log = |line: &str| {
        if let Some(log) = logger {
            log(line)
        }
    };
    writeVCF(
        calls,
        &format!("{}{name}", metadata.getOutputPath()),
        metadata
            .getReferenceData()
            .getReferenceSequenceDictionaryBroadcast(),
        metadata.getDefaultToolVCFHeaderLines().iter().cloned(),
        if logCounts && logger.is_some() {
            Some(&mut log)
        } else {
            None
        },
    )
}

#[cfg(feature = "gkl-bgzf")]
fn extractSimpleVariants<F>(
    simple: &[Contig],
    metadata: &Metadata<'_, '_, F>,
    options: &DiscoveryOptions<'_>,
) -> HtsResult<Vec<VariantContext>> {
    let calls = sv_simple_novel_adjacency_interpreter::makeInterpretationInPartitions(
        simple,
        metadata,
        options.truthVCF,
        options.truthIntervalPadding,
        Some(options.numPartitions),
    )?;
    writeCalls(
        calls.clone(),
        SIMPLE_CHIMERA_VCF_FILE_NAME,
        metadata,
        options.runInDebugMode,
    )?;
    Ok(calls)
}

#[cfg(feature = "gkl-bgzf")]
fn extractCpxVariants<F>(
    complex: &[Contig],
    metadata: &Metadata<'_, '_, F>,
    assemblyRawAlignments: &[SAMRecord],
    options: &DiscoveryOptions<'_>,
) -> HtsResult<Vec<VariantContext>> {
    let refs = metadata.getReferenceData();
    let calls = sv_cpx_variant_interpreter::makeInterpretationInPartitions(
        complex,
        refs.getReferenceSequenceDictionaryBroadcast(),
        refs.getReferenceBroadcast(),
        Some(options.numPartitions),
    )?;
    // Write the original CPX file before reinterpreting its events. If
    // reinterpretation fails, the already written files remain available.
    writeCalls(
        calls.clone(),
        COMPLEX_CHIMERA_VCF_FILE_NAME,
        metadata,
        options.runInDebugMode,
    )?;
    let simple = sv_segmented_cpx_variant_simple_variant_extractor::extractInPartitions(
        &calls,
        metadata,
        assemblyRawAlignments,
        options.truthVCF,
        options.truthIntervalPadding,
        Some(options.numPartitions),
    )?;
    writeCalls(
        simple.getReInterpretZeroOrOneSegmentCalls().to_vec(),
        REINTERPRETED_1_SEG_CALL_VCF_FILE_NAME,
        metadata,
        options.runInDebugMode,
    )?;
    writeCalls(
        simple.getReInterpretMultiSegmentsCalls().to_vec(),
        REINTERPRETED_MULTI_SEG_CALL_VCF_FILE_NAME,
        metadata,
        options.runInDebugMode,
    )?;
    Ok(simple.getMergedReinterpretedCalls())
}

#[cfg(feature = "gkl-bgzf")]
pub fn dispatchJobs<F>(
    contigs: &AssemblyContigsClassifiedByAlignmentSignatures,
    metadata: &Metadata<'_, '_, F>,
    assemblyRawAlignments: &[SAMRecord],
    writeSAMFiles: bool,
) -> HtsResult<Vec<VariantContext>> {
    dispatchJobsWithOptions(
        contigs,
        metadata,
        assemblyRawAlignments,
        writeSAMFiles,
        &DiscoveryOptions::default(),
    )
}

#[cfg(feature = "gkl-bgzf")]
pub fn dispatchJobsWithOptions<F>(
    contigs: &AssemblyContigsClassifiedByAlignmentSignatures,
    metadata: &Metadata<'_, '_, F>,
    assemblyRawAlignments: &[SAMRecord],
    writeSAMFiles: bool,
    options: &DiscoveryOptions<'_>,
) -> HtsResult<Vec<VariantContext>> {
    let mut calls = extractSimpleVariants(&contigs.simple, metadata, options)?;
    let reinterpreted =
        extractCpxVariants(&contigs.complex, metadata, assemblyRawAlignments, options)?;
    if writeSAMFiles {
        let header = metadata
            .getSampleSpecificData()
            .getHeaderBroadcast()
            .tryClone()
            .map_err(|e| exception(e.className(), e))?;
        contigs.writeSAMfilesForUnknown(
            metadata.getOutputPath(),
            assemblyRawAlignments,
            Arc::new(header),
        )?;
    }
    // Upstream extractInversions returns an empty list.
    calls.extend(reinterpreted);
    Ok(calls)
}

/// Local equivalent of runTool after the framework has supplied its read
/// header, reference, raw alignment records and VCF metadata.
#[cfg(feature = "gkl-bgzf")]
#[allow(clippy::too_many_arguments)]
pub fn runTool<F>(
    header: &SAMFileHeader,
    reference: &ReferenceMultiSparkSource<'_, F>,
    mut reads: Vec<SAMRecord>,
    discoverStageArgs: &Args,
    options: &DiscoveryOptions<'_>,
    nonCanonicalChromosomeNamesFile: Option<&str>,
    outputPrefix: &str,
    writeSAMFiles: bool,
    defaultToolVCFHeaderLines: &[VCFMetadataLine],
    logger: Option<&dyn Fn(&str)>,
) -> HtsResult<()> {
    runToolWithReads(
        header,
        reference,
        || {
            let [mapped] = getDefaultReadFilters();
            reads.retain(mapped);
            Ok(reads)
        },
        discoverStageArgs,
        options,
        nonCanonicalChromosomeNamesFile,
        outputPrefix,
        writeSAMFiles,
        defaultToolVCFHeaderLines,
        logger,
    )
}

#[cfg(feature = "gkl-bgzf")]
#[allow(clippy::too_many_arguments)]
fn runToolWithReads<F>(
    header: &SAMFileHeader,
    reference: &ReferenceMultiSparkSource<'_, F>,
    getReads: impl FnOnce() -> HtsResult<Vec<SAMRecord>>,
    discoverStageArgs: &Args,
    options: &DiscoveryOptions<'_>,
    nonCanonicalChromosomeNamesFile: Option<&str>,
    outputPrefix: &str,
    writeSAMFiles: bool,
    defaultToolVCFHeaderLines: &[VCFMetadataLine],
    logger: Option<&dyn Fn(&str)>,
) -> HtsResult<()> {
    validateParams(discoverStageArgs, options)?;
    let cnv = broadcastCNVCalls(header, options.cnvCallsFile)?;
    let path = getOutputPrefix(outputPrefix, header)?;
    let metadata = Metadata::new(
        discoverStageArgs,
        nonCanonicalChromosomeNamesFile,
        path,
        None,
        None,
        None,
        cnv.as_ref(),
        header,
        reference,
        defaultToolVCFHeaderLines,
        logger,
    )?;
    let reads = getReads()?;
    let contigs = preprocessInPartitions(&metadata, &reads, Some(options.numPartitions))?;
    let calls = dispatchJobsWithOptions(&contigs, &metadata, &reads, writeSAMFiles, options)?;
    drop(contigs);
    writeCalls(
        filterMergedVariantList(calls, discoverStageArgs)?,
        MERGED_VCF_FILE_NAME,
        &metadata,
        true,
    )
}

#[cfg(feature = "gkl-bgzf")]
pub(crate) fn instanceMain(tool: &str, raw: &[String]) -> HtsResult<()> {
    use crate::{
        gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
        gkl_bgzf::{with_compression, Level},
        read_walker_native,
        reads_spark_source::ReadsSparkSource,
        reference_spark_source::ReferenceSparkSource,
        reference_window_functions::IDENTITY_FUNCTION,
        spark_command_line_program::SparkCommandLineProgram,
        variant_walker::native::user,
    };
    use rupicard_barclay::argparser::command_line_argument_parser::{
        ArgumentSpec as Spec, CommandLineArgumentParser,
    };
    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

    let reinterpret = tool == "CpxVariantReInterpreterSpark";
    let mut specs = vec![
        Spec::new("min-align-length", "", false, false),
        Spec::new("min-mq", "mq", false, false),
        Spec::new("truth-vcf", "", false, false),
        Spec::new(
            "assembly-imprecise-evidence-overlap-uncertainty",
            "",
            false,
            false,
        ),
        Spec::new("imprecise-variant-evidence-threshold", "", false, false),
        Spec::new("cnv-calls", "", false, false),
        Spec::new("truth-interval-padding", "", false, false),
        Spec::new("max-callable-imprecise-deletion-size", "", false, false),
        Spec::new("debug-mode", "", true, false),
        Spec::new("non-canonical-contig-names-file", "alt-tigs", false, false),
    ];
    let toolDeclarations = if reinterpret {
        specs.extend(crate::cpx_variant_re_interpreter_spark::ARGUMENTS);
        crate::cpx_variant_re_interpreter_spark::DECLARATIONS
    } else {
        specs.extend([
            Spec::new("output", "O", false, false).required(),
            Spec::new("write-sam", "", true, false),
        ]);
        ASSEMBLY_DECLARATIONS
    };
    specs.extend([
        Spec::new("reference", "R", false, false).required(),
        Spec::new("bam-partition-size", "", false, false),
        Spec::new("use-nio", "", true, false),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        Spec::new("program-name", "", false, false),
    ]);
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    specs.extend(read_walker_native::ARGS.iter().copied().filter(|s| {
        matches!(
            s.name,
            "input"
                | "read-validation-stringency"
                | "disable-sequence-dictionary-validation"
                | "add-output-vcf-command-line"
                | "tmp-dir"
                | "QUIET"
                | "verbosity"
        )
    }));
    let args = CommandLineArgumentParser::new(&specs)
        .parseArguments(raw)
        .map_err(|e| Failure(1, e.message))?;
    let number = |name: &str, default| -> HtsResult<i32> {
        let Some(raw) = args.get(name) else {
            return Ok(default);
        };
        parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
            "Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
        )))
    };
    let params = Args {
        minAlignLength: number("min-align-length", Args::DEFAULT_MIN_ALIGNMENT_LENGTH)?,
        minMQ: number("min-mq", Args::ASSEMBLY_ALIGNMENT_MQ_FILTER_DEFAULT)?,
    };
    let mut options = DiscoveryOptions {
        truthVCF: args.get("truth-vcf"),
        assemblyImpreciseEvidenceOverlapUncertainty: number(
            "assembly-imprecise-evidence-overlap-uncertainty",
            Args::DEFAULT_ASSEMBLED_IMPRECISE_EVIDENCE_OVERLAP_UNCERTAINTY,
        )?,
        impreciseVariantEvidenceThreshold: number(
            "imprecise-variant-evidence-threshold",
            Args::DEFAULT_IMPRECISE_VARIANT_EVIDENCE_THRESHOLD,
        )?,
        cnvCallsFile: args.get("cnv-calls"),
        truthIntervalPadding: number("truth-interval-padding", 50)?,
        maxCallableImpreciseVariantDeletionSize: number(
            "max-callable-imprecise-deletion-size",
            Args::DEFAULT_MAX_CALLABLE_IMPRECISE_DELETION_SIZE,
        )?,
        runInDebugMode: args.get("debug-mode") == Some("true"),
        ..DiscoveryOptions::default()
    };
    let split = bamPartitionSplitSize(&args)?;
    crate::command_line_program_native::checkTempDir(args.get("tmp-dir"))?;
    let program = SparkCommandLineProgram::new(tool, &args);
    program.doWorkWithProperties(&args, localProperties, |context, parallelism| {
        let spec = HtsPath::new(args.get("reference").unwrap()).map_err(user)?;
        let reference = ReferenceMultiSparkSource::new(&spec, IDENTITY_FUNCTION)?;
        let dictionary = reference.getReferenceSequenceDictionary(None)?.ok_or_else(|| {
            let raw = spec.getRawInputString();
            user(format!("Fasta dict file for reference {raw} does not exist. Please see https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format for help creating it."))
        })?;
        let filters = read_walker_native::sam::spark_filters(&args, &["MappedReadFilter"])?;
        // initializeReads uses the merged header even for a single BAM. Keep
        // the header and the reader together through the entire traversal.
        let ctx = GATKSparkTool::initializeReads(
            &args, filters, context.workers, context.javaSerializer, split,
            Some(reference.getReferencePath()?), Some(&dictionary),
        )?;
        let source = ctx.reads.ok_or_else(|| user("Missing alignment header."))?;
        let input = HtsPath::new(args.get("input").unwrap()).map_err(user)?;
        if !input.isBam() {
            return Err(Failure(69, "Local assembly discovery currently supports BAM input.".into()));
        }
        let header = source.sharedHeader();
        let size = input.toPath().map_err(user)?.metadata().map_err(user)?.len();
        let (_, partitions) = ReadsSparkSource::bamPartitionLayout(
            size, split, args.get("use-nio") == Some("true"),
        );
        // groupBy uses the parent RDD's physical splits unless the caller
        // sets Spark's explicit default partition count.
        options.numPartitions = parallelism
            .unwrap_or_else(|| std::num::NonZeroUsize::new(partitions).unwrap());
        let lines = if args.get("add-output-vcf-command-line") == Some("false") {
            Vec::new()
        } else {
            let declarations = [DISCOVERY_DECLARATIONS, toolDeclarations, SPARK_DECLARATIONS].concat();
            GATKSparkTool::getDefaultToolVCFHeaderLines(tool, &args, &declarations)?
        };
        let load = || {
            let mut records = Vec::new();
            source.forEachOwnedRead(ctx.filters, None, false, |record| {
                records.push(record);
                Ok(())
            })?;
            Ok(records)
        };
        if reinterpret {
            return crate::cpx_variant_re_interpreter_spark::runTool(
                &header, &reference, load, &params, &options, args.get("non-canonical-contig-names-file"),
                args.get("cpx-vcf").unwrap(), args.get("prefix-out-vcf").unwrap(),
                &lines, Some(&|s| eprintln!("{s}")),
            );
        }
        with_compression(Level::Writer, args.get("use-jdk-deflater") == Some("true"), || {
            runToolWithReads(
                &header, &reference, load, &params, &options, args.get("non-canonical-contig-names-file"),
                args.get("output").unwrap(), args.get("write-sam") == Some("true"),
                &lines, Some(&|s| eprintln!("{s}")),
            )
        })
    })
}

#[cfg(feature = "gkl-bgzf")]
fn localProperties(entries: &mut Vec<(&str, &str)>) -> HtsResult<Option<std::num::NonZeroUsize>> {
    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
    let mut parallelism = None;
    entries.retain(|&(key, value)| match (key, value) {
        // No driver socket or console UI is created in local mode.
        ("spark.driver.host" | "spark.driver.bindAddress", "127.0.0.1")
        | ("spark.ui.showConsoleProgress", "false") => false,
        ("spark.default.parallelism", n) => {
            parallelism = Some(n);
            false
        }
        _ => true,
    });
    parallelism
        .map(|n| {
            parseInt(&JStr::from(n))
                .ok()
                .and_then(|v| usize::try_from(v).ok())
                .and_then(std::num::NonZeroUsize::new)
                .ok_or_else(|| Failure(3, format!("Invalid spark.default.parallelism: {n}")))
        })
        .transpose()
}

// Barclay renders explicitly provided values before defaults, in the
// original argument collection's declaration order within each group.
#[cfg(feature = "gkl-bgzf")]
const DISCOVERY_DECLARATIONS: &[(&str, Option<&str>)] = &[
    ("min-align-length", Some("50")),
    ("min-mq", Some("30")),
    ("truth-vcf", None),
    (
        "assembly-imprecise-evidence-overlap-uncertainty",
        Some("100"),
    ),
    ("imprecise-variant-evidence-threshold", Some("7")),
    ("cnv-calls", None),
    ("truth-interval-padding", Some("50")),
    ("max-callable-imprecise-deletion-size", Some("15000")),
    ("debug-mode", Some("false")),
    ("non-canonical-contig-names-file", None),
];

#[cfg(feature = "gkl-bgzf")]
const ASSEMBLY_DECLARATIONS: &[(&str, Option<&str>)] = &[
    ("output", None),
    ("write-sam", Some("false")),
];

#[cfg(feature = "gkl-bgzf")]
const SPARK_DECLARATIONS: &[(&str, Option<&str>)] = &[
    ("reference", None),
    ("input", None),
    ("read-validation-stringency", Some("SILENT")),
    ("interval-set-rule", Some("UNION")),
    ("interval-padding", Some("0")),
    ("interval-exclusion-padding", Some("0")),
    ("interval-merging-rule", Some("ALL")),
    ("bam-partition-size", Some("0")),
    ("use-nio", Some("false")),
    ("disable-sequence-dictionary-validation", Some("false")),
    ("add-output-vcf-command-line", Some("true")),
    ("sharded-output", Some("false")),
    ("num-reducers", Some("0")),
    ("create-output-bam-index", Some("true")),
    ("output-cram-version", Some("3.1")),
    ("create-output-bam-splitting-index", Some("true")),
    ("splitting-index-granularity", Some("4096")),
    ("create-output-variant-index", Some("true")),
    ("program-name", None),
    ("spark-master", None),
    ("conf", None),
    ("spark-verbosity", None),
    ("tmp-dir", None),
];

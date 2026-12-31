//! Shared file traversal for ordinary and ramped calling. Ramped execution
//! has its own region preparation, downsampling and checkpoint lifecycle.
#![allow(non_snake_case)]

use super::*;
use crate::{
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    assembly_based_caller_utils_native::{AssemblyRegionReads, FinalizationOptions},
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    assembly_region_iterator::AssemblyRegionIterator,
    assembly_region_trimmer_native::AssemblyRegionTrimmer,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotyping_engine_native::GenotypingEngine,
    haplotype_caller_genotyping_engine_native::{
        annotations::CallAnnotations, call_events::OrdinaryGenotypingOptions,
        HaplotypeCallerGenotypingEngine,
    },
    homogeneous_ploidy_model::HomogeneousPloidyModel,
    independent_sample_genotypes_model::IndependentSampleGenotypesModel,
    indexed_sample_list::IndexedSampleList,
    interval_utils::assembly::{getIntervalsWithFlanks, groupIntervalsByContig},
    math_utils_native::Log10Math,
    output_mode::OutputMode,
    pairhmm_likelihood_calculation_engine::PCRErrorModel,
    pileup_detection_argument_collection::PileupDetectionArgumentCollection,
    read_walker_native::ReadsPathDataSource,
    reference_confidence_mode::ReferenceConfidenceMode,
    reference_context_native::ReferenceContext,
    variant_annotator_engine_native::reads::VariantAnnotatorEngine,
    variant_overlap_annotator_native::VariantOverlapAnnotator,
    variant_walker_base_native::{enabled, internal, writerError},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMRecord,
    variant::variantcontext::writer::{Options, OutputType, VariantContextWriterBuilder},
    variant::vcf::VCFReader,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{cell::RefCell, collections::BTreeSet, path::Path, rc::Rc};

#[derive(Clone, Copy, PartialEq, Eq)]
enum FileCaller {
    Ordinary,
    Spark,
    #[cfg(feature = "gkl-bgzf")]
    Ramped,
}

impl FileCaller {
    fn name(self) -> &'static str {
        match self {
            Self::Ordinary => "HaplotypeCaller",
            Self::Spark => crate::haplotype_caller_spark::NAME,
            #[cfg(feature = "gkl-bgzf")]
            Self::Ramped => "RampedHaplotypeCaller",
        }
    }

    fn deterministic(self) -> bool {
        match self {
            Self::Ordinary => crate::assembly_region_walker_native::nonRandomDownsamplingMode(),
            Self::Spark => false,
            #[cfg(feature = "gkl-bgzf")]
            Self::Ramped => crate::ramped_haplotype_caller::nonRandomDownsamplingMode(),
        }
    }

    fn run_os(self, raw: &[std::ffi::OsString]) -> std::process::ExitCode {
        let args = raw.iter().map(|s| s.to_str().map(str::to_owned))
            .collect::<Option<Vec<_>>>();
        crate::variant_walker::native::report(match args {
            Some(args) => run_file(self, &args),
            None => Err(Failure(1, format!("{} requires UTF-8 command arguments.", self.name()))),
        })
    }
}

pub(crate) fn run_cli_os(raw: &[std::ffi::OsString]) -> std::process::ExitCode {
    FileCaller::Ordinary.run_os(raw)
}

pub(crate) fn run_spark_cli_os(raw: &[std::ffi::OsString]) -> std::process::ExitCode {
    FileCaller::Spark.run_os(raw)
}

#[cfg(feature = "gkl-bgzf")]
pub(crate) fn run_ramped_cli_os(raw: &[std::ffi::OsString]) -> std::process::ExitCode {
    FileCaller::Ramped.run_os(raw)
}

pub(crate) fn validate_args(tool: &str, raw: &[String]) -> HtsResult<bool> {
    let fields = specs(if tool == "HaplotypeCallerSpark" { FileCaller::Spark } else { FileCaller::Ordinary });
    let args = CommandLineArgumentParser::new(&fields).parseArgumentsWithPlugins(raw, |_| Ok(()))
        .map_err(|e| Failure(1, e.message))?;
    if args.get("help") == Some("true") || args.get("version") == Some("true") { return Ok(false); }
    validate_caller_options(&args)?;
    Ok(true)
}

pub(crate) fn validate_caller_options(args: &ParsedArguments<'_>) -> HtsResult<()> {
    integer(args, "native-pair-hmm-threads", 4)?;
    integer(args, "sample-ploidy", 2)?;
    if args.has("bam-writer-type") { crate::haplotype_bam_writer_native::WriterType::from_cli(args.get("bam-writer-type"))?; }
    if let Some(value) = args.get("emit-ref-confidence") {
        if !matches!(value, "NONE" | "GVCF" | "BP_RESOLUTION") { return Err(badEnum("emit-ref-confidence",value)); }
    }
    Ok(())
}

pub(crate) fn spark_fields() -> Vec<Spec<'static>> {
    specs(FileCaller::Spark)
}

pub(crate) fn run_spark_stage(raw: &[String]) -> HtsResult<()> {
    run_file(FileCaller::Spark, raw)
}

fn specs(caller: FileCaller) -> Vec<Spec<'static>> {
    let mut fields = crate::read_walker_native::ARGS.iter().copied()
        .filter(|s| s.name != "add-output-sam-program-record").collect::<Vec<_>>();
    for spec in &mut fields {
        if matches!(spec.name, "output" | "reference") { spec.required = true; }
    }
    fields.push(crate::read_walker_native::SEQUENCE_DICTIONARY);
    fields.extend(AssemblyBasedCallerArgumentCollection::smithWatermanArguments());
    fields.push(crate::joint_arguments::dbsnp_argument_collection::ARGUMENT);
    fields.extend([
        Spec::new("emit-ref-confidence", "ERC", false, false),
        Spec::new("sample-name", "ALIAS", false, false),
        Spec::new("sample-ploidy", "ploidy", false, false),
        Spec::new("standard-min-confidence-threshold-for-calling", "stand-call-conf", false, false),
        Spec::new("kmer-size", "", false, true),
        Spec::new("gvcf-gq-bands", "GQB", false, true),
        Spec::new("max-mnp-distance", "mnp-dist", false, false),
        Spec::new("min-base-quality-score", "mbq", false, false),
        Spec::new("alleles", "", false, false).taggable(),
        Spec::new("force-call-filtered-alleles", "genotype-filtered-alleles", true, false),
        Spec::new("comparison", "comp", false, true).taggable(),
        Spec::new("annotation", "A", false, true),
        Spec::new("annotation-group", "G", false, true),
        Spec::new("annotations-to-exclude", "AX", false, true),
        Spec::new("enable-all-annotations", "", true, false),
    ]);
    for name in [
        "max-reads-per-alignment-start", "min-assembly-region-size", "max-assembly-region-size",
        "assembly-region-padding", "active-probability-threshold", "max-prob-propagation-distance",
        "padding-around-indels", "padding-around-snps", "padding-around-strs",
        "max-extension-into-assembly-region-padding-legacy", "indel-size-to-eliminate-in-ref-model",
        "mapping-quality-threshold-for-genotyping", "keep-rg", "activeregion-alt-multiplier",
        "native-pair-hmm-threads", "pair-hmm-implementation", "pcr-indel-model",
        "heterozygosity", "indel-heterozygosity", "heterozygosity-stdev",
        "max-alternate-alleles", "max-genotype-count", "assembly-region-out",
        "kmer-length-for-read-error-correction", "min-observations-for-kmer-to-be-solid",
        "num-pruning-samples", "min-dangling-branch-length",
        "max-num-haplotypes-in-population", "min-pruning",
        "adaptive-pruning-initial-error-rate", "pruning-lod-threshold",
        "pruning-seeding-lod-threshold", "max-unpruned-variants",
        "haplotype-debug-histogram-output", "num-matching-bases-in-dangling-end-to-recover",
        "error-correction-log-odds", "debug-assembly-variants-out",
    ] { fields.push(Spec::new(name, "", false, false)); }
    for name in [
        "floor-blocks", "force-active", "enable-legacy-assembly-region-trimming",
        "disable-optimizations", "do-not-run-physical-phasing", "dont-genotype",
        "just-determine-active-regions", "do-not-correct-overlapping-quality",
        "use-filtered-reads-for-annotations", "disable-spanning-event-genotyping",
        "native-pair-hmm-use-double-precision", "annotate-with-num-discovered-alleles",
        "disable-tool-default-annotations", "create-output-variant-index", "create-output-variant-md5",
        "sites-only-vcf-output", "lenient", "error-correct-reads",
        "dont-increase-kmer-sizes-for-cycles", "allow-non-unique-kmers-in-ref",
        "recover-all-dangling-branches", "enable-legacy-graph-cycle-detection",
        "adaptive-pruning", "do-not-recover-dangling-branches",
        "recover-dangling-heads",
        "linked-de-bruijn-graph", "disable-artificial-haplotype-recovery",
    ] { fields.push(Spec::new(name, "", true, false)); }
    match caller {
        FileCaller::Ordinary => {
            crate::read_walker_native::sam::ReadToolOptions::assembly_writer_options(&mut fields);
            fields.extend([
                Spec::new("bam-output", "bamout", false, false),
                Spec::new("bam-writer-type", "", false, false),
            ]);
        }
        FileCaller::Spark => crate::haplotype_caller_spark::extendArguments(&mut fields),
        #[cfg(feature = "gkl-bgzf")]
        FileCaller::Ramped => fields.extend(crate::ramped_haplotype_caller::checkpoint_specs()),
    }
    fields
}

fn usage(caller: FileCaller, fields: &[Spec<'_>], hidden: bool) -> String {
    use std::fmt::Write;
    let name = caller.name();
    let mut text = format!(
        "USAGE: {name} -R reference.fasta -I reads.bam -O calls.vcf [arguments]\n\
         Version:4.7.0.0\n\nNative germline calling with local assembly.\n\
         Use -ERC GVCF or -ERC BP_RESOLUTION for reference confidence.\n"
    );
    if caller == FileCaller::Spark {
        text.push_str("Evaluation only. The local Spark backend supports ordered fast shards. Strict and shuffle modes are unavailable.\n");
    }
    #[cfg(feature = "gkl-bgzf")]
    if caller == FileCaller::Ramped {
        text.push_str("Deterministic downsampling. Use --off-ramp-type PRE_ASSEMBLER_OFF with --off-ramp-file PATH to save pre-assembly regions.\n\
                       Checkpoint restore, post-assembly and pre-filter checkpoints are unavailable.\n");
    }
    for required in [true, false] {
        text.push_str(if required { "\nRequired Arguments:\n" } else { "\nOptional Arguments:\n" });
        for field in fields.iter().filter(|f| f.required == required) {
            if !hidden && matches!(field.name, "error-correct-reads" | "error-correction-log-odds"
                | "kmer-length-for-read-error-correction" | "min-observations-for-kmer-to-be-solid"
                | "enable-legacy-graph-cycle-detection"
                | "debug-assembly-variants-out" | "haplotype-debug-histogram-output" | "num-matching-bases-in-dangling-end-to-recover"
                | "do-not-recover-dangling-branches"
                | "disable-artificial-haplotype-recovery" | "ramps-debug-reads" | "ramps-debug-post-assembler-on") {
                continue;
            }
            write!(text, "--{}", field.name).unwrap();
            if !field.short.is_empty() && field.short != field.name {
                write!(text, ",-{}", field.short).unwrap();
            }
            text.push_str(if field.flag { " <Boolean>" } else { " <value>" });
            if field.collection { text.push_str(" (repeatable)"); }
            match field.name {
                "bam-writer-type" => text.push_str(" ALL_POSSIBLE_HAPLOTYPES, CALLED_HAPLOTYPES (default), NO_HAPLOTYPES, or CALLED_HAPLOTYPES_NO_READS"),
                "recover-dangling-heads" => text.push_str(" (deprecated, recovery is enabled by default)"),
                "off-ramp-type" => text.push_str(" NONE or PRE_ASSEMBLER_OFF"),
                "on-ramp-type" => text.push_str(" NONE only"),
                "on-ramp-file" | "ramps-debug-post-assembler-on" => text.push_str(" (restore unavailable)"),
                _ => {}
            }
            text.push('\n');
        }
    }
    text.push_str("--help,-h\n--version\n--arguments_file <path>\n--showHidden <Boolean>\n");
    text
}

use crate::assembly_region_argument_collection::{integer, double};
fn bindAssemblyOptions(args: &ParsedArguments<'_>, caller: &mut AssemblyBasedCallerArgumentCollection) -> HtsResult<()> {
    caller.bindSmithWatermanArguments(args)?;
    let hc = &mut caller.assemblerArgs;
    hc.haplotypeHistogramOutput = args.get("haplotype-debug-histogram-output").map(std::path::PathBuf::from);
    hc.useAdaptivePruning = enabled(args, "adaptive-pruning", hc.useAdaptivePruning);
    hc.doNotRecoverDanglingBranches = enabled(args, "do-not-recover-dangling-branches", hc.doNotRecoverDanglingBranches);
    hc.useLinkedDeBruijnGraph = enabled(args, "linked-de-bruijn-graph", hc.useLinkedDeBruijnGraph);
    hc.disableArtificialHaplotypeRecovery = enabled(args, "disable-artificial-haplotype-recovery", hc.disableArtificialHaplotypeRecovery);
    // GATK accepts the deprecated recover-dangling-heads flag without changing assembly.
    hc.assemblerArgs.bindAssemblyOptions(args)
}

fn log10(value: f64) -> f64 {
    rupicard_jdk::java::lang::math::log10_with_reciprocal(value, crate::math_utils_native::reciprocalEstimate)
}
fn badEnum(key: &str, raw: &str) -> Failure {
    if key == "emit-ref-confidence" {
        return Failure(1, format!("Argument {key} has a bad value: {raw}. '{raw}' is not a valid value for ReferenceConfidenceMode. Allowed values are Possible values: {{NONE, BP_RESOLUTION, GVCF}} "));
    }
    Failure(1, format!("Argument {key} has a bad value: {raw}"))
}

fn warn(message: &str) {
    if crate::command_line_program_native::warnEnabled() { eprintln!("{message}"); }
}
fn info(message: &str) {
    if crate::command_line_program_native::infoEnabled() { eprintln!("{message}"); }
}

fn confidenceFailure(error: ConfidenceError) -> Failure {
    use crate::alignment_utils::AlignmentError;
    match error {
        ConfidenceError::Failure(error) => error,
        ConfidenceError::Alignment(error) => {
            let class = match &error {
                AlignmentError::IllegalArgument(_) => "java.lang.IllegalArgumentException",
                AlignmentError::NegativeArraySize(_) => "java.lang.NegativeArraySizeException",
                AlignmentError::ArrayIndexOutOfBounds(_) => "java.lang.ArrayIndexOutOfBoundsException",
                AlignmentError::OutOfMemory => "java.lang.OutOfMemoryError",
            };
            crate::queryname_sam::exception(class,error)
        }
        ConfidenceError::Evidence(error) => Failure(3,format!("Reference-confidence evidence error: {error:?}")),
    }
}

/// Parse genuine file arguments, run native activity/assembly/PairHMM/genotyping,
/// and close the VCF writer even if traversal reports an error. Unsupported
/// arguments remain parser errors until their actual engines are connected.
pub fn runOrdinary(raw: &[String]) -> HtsResult<()> {
    run_file(FileCaller::Ordinary, raw)
}

fn run_file(caller: FileCaller, raw: &[String]) -> HtsResult<()> {
    // Main handles an explicit raw version token before tool parsing. An
    // argument-file version request still uses the Barclay branch below.
    if raw.iter().any(|arg| matches!(arg.as_str(), "--version" | "-version")) {
        crate::main_program::printVersionInfo();
        return Ok(());
    }
    let fields = specs(caller);
    let args = CommandLineArgumentParser::new(&fields).parseArgumentsWithPlugins(raw, |_| Ok(()))
        .map_err(|e| Failure(1, e.message))?;
    if args.get("help") == Some("true") {
        eprint!("{}", usage(caller, &fields, args.get("showHidden") == Some("true")));
        return Ok(());
    }
    if args.get("version") == Some("true") {
        eprintln!("Version:4.7.0.0");
        println!("Tool returned:\n0");
        return Ok(());
    }
    let execute = || run_bound(caller, &args, &fields);
    if caller == FileCaller::Spark {
        crate::haplotype_caller_spark::runTool(&args, execute)
    } else {
        execute()
    }
}

fn run_bound(caller: FileCaller, args: &ParsedArguments<'_>, fields: &[Spec<'_>]) -> HtsResult<()> {
    #[cfg(feature = "gkl-bgzf")]
    let checkpoint = match caller {
        FileCaller::Ordinary | FileCaller::Spark => None,
        FileCaller::Ramped => Some(crate::ramped_haplotype_caller::bind(&args)?),
    };
    let tool_name = caller.name();
    let bamKind = if caller == FileCaller::Ordinary {
        Some(crate::haplotype_bam_writer_native::WriterType::from_cli(args.get("bam-writer-type"))?)
    } else { None };
    let spark_output = caller == FileCaller::Spark;
    let deterministic = caller.deterministic();
    let verbosity = crate::logging_utils::bindVerbosity(args.get("verbosity"))?;
    // Barclay converts this field even for a non-vector PairHMM branch.
    let nativeThreads = integer(&args,"native-pair-hmm-threads",4)?;
    let mode = match args.get("emit-ref-confidence").unwrap_or("NONE") {
        "NONE" => ReferenceConfidenceMode::NONE,
        "GVCF" => ReferenceConfidenceMode::GVCF,
        "BP_RESOLUTION" => ReferenceConfidenceMode::BP_RESOLUTION,
        other => return Err(badEnum("emit-ref-confidence", other)),
    };
    let emit = mode != ReferenceConfidenceMode::NONE;
    let selection = super::caller::resolveCallAnnotations(&args,emit)?;
    let regionArgs = AssemblyRegionArgumentCollection::fromArguments(args)?;
    crate::required_interval_argument_collection::ReadIntervalOptions::bind(&args)?;
    let mut callerArgs = AssemblyBasedCallerArgumentCollection::default();
    bindAssemblyOptions(args, &mut callerArgs)?;
    callerArgs.minBaseQualityScore = i8::try_from(integer(&args,"min-base-quality-score",10)?)
        .map_err(|_| badEnum("min-base-quality-score",args.get("min-base-quality-score").unwrap_or("")))?;
    let mut init = InitializationArguments {
        samplePloidy: integer(&args,"sample-ploidy",2)?,
        standardConfidenceForCalling: double(&args,"standard-min-confidence-threshold-for-calling",30.0)?,
        annotateAllSitesWithPLs: false,
        doNotRunPhysicalPhasing: enabled(&args,"do-not-run-physical-phasing",false),
        dontGenotype: enabled(&args,"dont-genotype",false),
        emitReferenceConfidence: mode,
        floorBlocks: enabled(&args,"floor-blocks",false),
        baseQualityScoreThreshold: 18,
    };
    let mnp = integer(&args,"max-mnp-distance",0)?;
    let mq = integer(&args,"mapping-quality-threshold-for-genotyping",20)?;
    let indelSize = integer(&args,"indel-size-to-eliminate-in-ref-model",10)?;
    let maxAlt = integer(&args,"max-alternate-alleles",6)?;
    let maxGenotypes = integer(&args,"max-genotype-count",1024)?;
    let heterozygosity = double(&args,"heterozygosity",0.001)?;
    let indelHeterozygosity = double(&args,"indel-heterozygosity",0.000125)?;
    let heterozygosityStdev = double(&args,"heterozygosity-stdev",0.01)?;
    let altMultiplier = double(&args,"activeregion-alt-multiplier",1.0)?;
    let correctOverlap = !enabled(&args,"do-not-correct-overlapping-quality",false);
    let forceCallFiltered = enabled(&args,"force-call-filtered-alleles",false);
    let bands = if args.has("gvcf-gq-bands") {
        args.values("gvcf-gq-bands").iter().map(|s| crate::apply_bqsr_unique_arguments::integer("gvcf-gq-bands",s)).collect::<HtsResult<Vec<_>>>()?
    } else { defaultGQBands() };
    // Preserve the user ordering: GVCFWriter validates it; never sort or dedup.
    let referenceInput = crate::required_reference_input_argument_collection::RequiredReferenceInputArgumentCollection::new(args.get("reference"))?;
    use crate::reference_input_argument_collection::ReferenceInputArgumentCollection;
    let referencePath = referenceInput.getReferenceSpecifier().expect("required reference")
        .toPath().map_err(crate::gatk_path::inputPathFailure)?;
    let _inflater = rupicard_core::helpers::hts_records::native_inflater(
            args.get("use-jdk-inflater") == Some("true"),
        ).map_err(|err| crate::failure::Failure(3, err.to_string()))?;
    crate::logging_utils::withBoundVerbosity(verbosity, ||
        crate::queryname_sam::withCommandLineStartup(&args,crate::gkl_bgzf::Level::Launcher,None,|_temp| {
    let master = crate::gatk_tool_native::load_master_for_reads(&args)?;
    let referenceDictionary = crate::gatk_tool_native::with_reference_dictionary(referencePath,|d|Ok(d.clone()))?;
    let alleleTag = args.tags("alleles").first().and_then(Option::as_deref);
    let alleleSource = args.get("alleles").filter(|value| alleleTag.is_some() || *value != "null")
        .map(|path| FeatureDataSource::new(path,alleleTag)).transpose()?;
    // Activity lookahead and region calling share the feature source, as in
    // FeatureManager. A callback borrows it only for a single synchronous query;
    // no cached VariantContext reference survives the borrow or a cache refill.
    let mut alleles = RefCell::new(alleleSource);
    let mut overlapSources = VariantOverlapAnnotator::tracks(&args)?;
    let dbTag = args.tags("dbsnp").first().and_then(Option::as_deref);
    if let Some(path) = args.get("dbsnp").filter(|value| dbTag.is_some() || *value != "null") {
        overlapSources.push(FeatureDataSource::new(path,dbTag)?);
    }
    let overlapDictionaries = overlapSources.iter().map(FeatureDataSource::getSequenceDictionary)
        .collect::<HtsResult<Vec<_>>>()?.into_iter().flatten().collect::<Vec<_>>();
    let overlaps = VariantOverlapAnnotator::new(&args,overlapSources)?.withQueryLookahead(1000);
    let mut annotationEngine = VariantAnnotatorEngine::default().withOverlaps(overlaps);
    let mut overlapHeaderLines = Vec::new();
    annotationEngine.overlapHeaderLines(&mut overlapHeaderLines)?;
    let featureResult = (|| {
    let mut reads = ReadsPathDataSource::open(&args,Some(referencePath),false)?;
    let result = (|| {
        let header = reads.getSharedHeader();
        if caller == FileCaller::Spark {
            crate::haplotype_caller_spark::validateHeader(&header)?;
        }
        if !enabled(&args,"disable-sequence-dictionary-validation",false) {
            let featureDictionary = alleles.borrow().as_ref()
                .map(FeatureDataSource::getSequenceDictionary).transpose()?.flatten();
            let featureSequences = featureDictionary.as_ref().map(crate::gatk_tool_native::sequences).transpose()?;
            let overlapSequences = overlapDictionaries.iter().map(crate::gatk_tool_native::sequences).collect::<HtsResult<Vec<_>>>()?;
            let features = featureSequences.as_deref().into_iter().chain(overlapSequences.iter().map(Vec::as_slice)).collect::<Vec<_>>();
            crate::gatk_tool_native::InputHeaders::for_reads(master.as_ref(),
                Some(crate::gatk_tool_native::sequences(&referenceDictionary)?),
                header.getSequenceDictionary(),reads.has_cram)?.validate_sequence_dictionaries(None,&features)?;
        }
        let intervalDictionary = master.as_ref().unwrap_or(&referenceDictionary);
        let suppliedIntervals = !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
        let intervals = if suppliedIntervals {
            let specs=args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
            crate::required_interval_argument_collection::resolveIntervals(&specs,&args,intervalDictionary)?
        } else {
            crate::genome_loc_sorted_set_native::createSetFromSequenceDictionary(header.getSequenceDictionary())?
        };
        let shardPlan = if caller == FileCaller::Spark {
            Some(crate::haplotype_caller_spark::plan(args, &intervals, intervalDictionary)?)
        } else { None };
        let selected = initializeSamples(&header,args.get("sample-name"))?;
        init.validateAndInitializeArgs(selected.samplesList.len(),None::<fn()->HtsResult<()>>,info)?;
        let sampleNames = selected.samplesList.iter().map(|s|Some(s.encode_utf16().collect::<Vec<_>>().into())).collect::<Vec<_>>();
        let samples = IndexedSampleList::fromArray(Some(&sampleNames)).map_err(crate::genotyping_data::sampleError)?;
        let ploidy = HomogeneousPloidyModel::new(Some(&samples),init.samplePloidy).map_err(crate::genotyping_data::sampleError)?;
        let assumedSingleSample = (selected.samplesList.len()==1).then(||selected.samplesList[0]);
        let math = Log10Math {exp:rupicard_jdk::java::lang::math::exp_f64,log10,
            pow10:rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10,
            factorialLog:commons_math::combinatorics::factorial_log};
        let af = AlleleFrequencyCalculator::makeCalculator(heterozygosity,heterozygosityStdev,indelHeterozygosity,init.samplePloidy,math);
        let mut genotyping = GenotypingEngine::new(OutputMode::EMIT_VARIANTS_ONLY,init.standardConfidenceForCalling,init.annotateAllSitesWithPLs);
        let model = IndependentSampleGenotypesModel::new();
        let annotateDiscovered = enabled(&args,"annotate-with-num-discovered-alleles",false);
        let mut caller = HaplotypeCallerGenotypingEngine {genotypingEngine:&mut genotyping,
            alleleFrequencyCalculator:&af,genotypingModel:&model,maxAlternateAlleles:maxAlt,annotateDiscovered,
            genotypeAssignmentMethod:GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN,
            usePosteriorProbabilitiesToCalculateQual:false,referenceConfidenceMode:mode,
            snpHeterozygosity:heterozygosity,indelHeterozygosity,dragstrParams:None,dontUseDragstrPriors:false,dragstrHetHomRatio:2};
        let mut random = crate::utils::getRandomGenerator();
        let mut annotations = CallAnnotations {annotationEngine:&mut annotationEngine,
            genotypeAnnotations:&selection.genotypes,infoAnnotations:&selection.info,useRawAnnotations:selection.useRawAnnotations,
            sequenceDictionary:header.getSequenceDictionary(),math:&math,random:&mut random};
        let genotypingOptions = OrdinaryGenotypingOptions {samplePloidy:init.samplePloidy,
            maxGenotypeCountToEnumerate:maxGenotypes,informativeReadOverlapMargin:2,
            disableSpanningEventGenotyping:enabled(&args,"disable-spanning-event-genotyping",false),
            emitReferenceConfidence:emit,useFilteredReadMapForAnnotations:enabled(&args,"use-filtered-reads-for-annotations",false),
            doPhysicalPhasing:!init.doNotRunPhysicalPhasing};
        let ploidyRegions = PloidyRegions::default();
        let mut activeGenotypers = init.initializeActiveRegionEvaluationGenotyperEngine(&ploidyRegions,|active|
            ActiveRegionEvaluationGenotyper::new(&active,heterozygosity,heterozygosityStdev,indelHeterozygosity,maxAlt,annotateDiscovered,math))?;
        let mut activityModel = RefVsAnyModel::new(30,false);
        let mut snps = RefVsAnyModel::new(30,false);
        let mut referenceModel = crate::reference_confidence_model::native::ReferenceConfidenceModel::new();
        let pcr = match args.get("pcr-indel-model").unwrap_or("CONSERVATIVE") {
            "NONE"=>PCRErrorModel::NONE,"HOSTILE"=>PCRErrorModel::HOSTILE,
            "AGGRESSIVE"=>PCRErrorModel::AGGRESSIVE,"CONSERVATIVE"=>PCRErrorModel::CONSERVATIVE,
            value=>return Err(badEnum("pcr-indel-model",value)),
        };
        let mut hmm = crate::assembly_based_caller_utils_native::createLikelihoodCalculationEngine(
            pcr,
            args.get("pair-hmm-implementation").unwrap_or("FASTEST_AVAILABLE"),
            crate::pairhmm_native_argument_collection::PairHMMNativeArgumentCollection {
                pairHmmNativeThreads:nativeThreads,
                useDoublePrecision:enabled(&args,"native-pair-hmm-use-double-precision",false),
            },
            |value| badEnum("pair-hmm-implementation", value),
        )?;
        // HaplotypeCallerEngine.initialize rejects ordinary AS annotations
        // in NONE mode, even though their annotation class has a finalized
        // value method. GVCF and BP_RESOLUTION use the raw annotation path.
        if !emit && selection.info.iter().any(|annotation| {
            use crate::variant_annotator_engine_native::InfoFieldAnnotation::*;
            matches!(annotation, ASInbreedingCoeff | ASRMSMappingQuality
                | ASBaseQualityRankSumTest | ASMappingQualityRankSumTest
                | ASReadPosRankSumTest | ASFisherStrand | ASStrandOddsRatio | ASQualByDepth)
        }) {
            return Err(Failure(2,"Allele-specific annotations are not yet supported in the VCF mode".into()));
        }
        let headerArgs = HeaderArguments {annotateDiscovered,supportVariants:false,
            doNotRunPhysicalPhasing:init.doNotRunPhysicalPhasing,flowAssemblyCollapseHKerSize:0,
            filterAlleles:false,emitReferenceConfidence:emit,dragstrParams:false,
            genotypeAssignmentMethod:GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN};
        let mut metadata=overlapHeaderLines;
        let defaults=fields.iter().map(|f|(f.name,None)).collect::<Vec<_>>();
        // Spark passes an empty metadata set to makeVCFHeader, including when
        // called by ReadsPipelineSpark with a private intermediate input.
        if !spark_output {
            crate::variant_walker_base_native::getDefaultToolVCFHeaderLines(&mut metadata,&args,tool_name,&defaults)?;
        }
        let mut vcfHeader=makeVCFHeader(header.getSequenceDictionary(),&selected.samplesList,metadata,
            super::caller::resolvedAnnotationDescriptions(&headerArgs,&selection)?,&headerArgs)?;
        // Validate assembly options before creating or truncating the output VCF.
        let assembler=callerArgs.createReadThreadingAssembler()?;
        let mut eventOutput = args.get("debug-assembly-variants-out").map(|path| {
            let dict = header.getSequenceDictionary();
            let eventHeader = makeVCFHeader(dict, &selected.samplesList, Vec::new(),
                super::caller::resolvedAnnotationDescriptions(&headerArgs, &selection)?, &headerArgs)?;
            super::assembly_events::AssemblyEventWriter::open(path, dict, eventHeader)
        }).transpose()?;
        let output = HtsPath::new(args.get("output").expect("required output")).map_err(internal)?;
        let outputPath=output.toPath().map_err(crate::gatk_path::inputPathFailure)?;
        let mut builder=VariantContextWriterBuilder::new();builder.clearOptions();
        builder.setOutputPath(outputPath).map_err(writerError)?;
        if VariantContextWriterBuilder::determineOutputTypeFromFile(outputPath).map_err(writerError)?==OutputType::UNSPECIFIED {
            builder.setOutputFileType(OutputType::VCF).map_err(writerError)?;
        }
        builder.setReferenceDictionary(Some(header.getSequenceDictionary().clone()));
        // VariantsSparkSink only indexes block-compressed VCFs.
        let indexable = !spark_output || args.get("output")
            .is_some_and(|p| p.ends_with(".vcf.gz") || p.ends_with(".vcf.bgz"));
        if indexable && enabled(&args,"create-output-variant-index",true) {
            builder.setOption(Options::INDEX_ON_THE_FLY);
        }
        if enabled(&args,"sites-only-vcf-output",false) {builder.setOption(Options::DO_NOT_WRITE_GENOTYPES);}
        if enabled(&args,"lenient",false) {builder.setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER);}
        builder.setCreateMD5(enabled(&args,"create-output-variant-md5",false));
        #[cfg(feature = "gkl-bgzf")]
        let mut ramps = checkpoint.as_ref().map(|options| {
            let temp = _temp.map(Path::to_owned).unwrap_or_else(std::env::temp_dir);
            crate::ramped_haplotype_caller::buildHaplotypeCallerEngine(options, &temp)
        }).transpose()?;
        let produced = (|| {
        let written = super::bamout::withOutput(args, &header, bamKind, |mut bam| {
        #[cfg(feature = "gkl-bgzf")]
        let spark_dictionary;
        #[cfg(feature = "gkl-bgzf")]
        let sink: Box<dyn ruhtsjdk::htsjdk::variant::variantcontext::writer::VariantContextWriter + '_> =
            if spark_output && indexable && !["lenient", "sites-only-vcf-output", "create-output-variant-md5"]
                .iter().any(|key| enabled(&args,key,false)) {
                spark_dictionary = vcfHeader.getSequenceDictionary().map_err(internal)?;
                let index = enabled(&args,"create-output-variant-index",true).then(|| {
                    let mut path = outputPath.as_os_str().to_os_string();
                    path.push(".tbi");
                    std::path::PathBuf::from(path)
                });
                Box::new(crate::variants_spark_sink::PartitionWriter::open(
                    outputPath, index.as_deref(), spark_dictionary.as_ref(), false,
                ).map_err(writerError)?)
            } else {
                builder.build().map_err(writerError)?
            };
        #[cfg(not(feature = "gkl-bgzf"))]
        let sink = builder.build().map_err(writerError)?;
        let mut writer=HaplotypeCallerWriter::new(sink,mode,&bands,init.floorBlocks)?;
        let traversal=(|| {
            writer.writeHeader(&mut vcfHeader)?;
            let mut filters=HCReadFilters::new(&args,header.getSequenceDictionary())?;
            let trimmer=AssemblyRegionTrimmer::new(&regionArgs,Some(header.getSequenceDictionary()))?;
            let pileupArgs=PileupDetectionArgumentCollection::default();
            let assemblyOptions=AssemblyOptions {caller:&callerArgs,pileupDetectionArgs:&pileupArgs,maxMnpDistance:mnp,
                mappingQualityThreshold:mq,keepRG:args.get("keep-rg"),doNotCorrectOverlappingBaseQualities:!correctOverlap,
                dontGenotype:init.dontGenotype,disableOptimizations:enabled(&args,"disable-optimizations",false)};
            let finalization=FinalizationOptions {errorCorrectReads:callerArgs.assemblerArgs.assemblerArgs.errorCorrectReads,dontUseSoftClippedBases:callerArgs.dontUseSoftClippedBases,
                minTailQuality:callerArgs.minBaseQualityScore.wrapping_sub(1),correctOverlappingBaseQualities:correctOverlap,
                softClipLowQualityEnds:callerArgs.softClipLowQualityEnds,overrideSoftclipFragmentCheck:callerArgs.overrideSoftclipFragmentCheck,
                trackHardclippedReads:true};
            let mut regionOut=args.get("assembly-region-out").map(|path|std::fs::File::create(Path::new(path)).map_err(writerError)).transpose()?;
            if let Some(out)=regionOut.as_mut() {crate::assembly_region_walker_native::initializeAssemblyRegionOutputStreams(out).map_err(writerError)?;}
            let mut reference=ReferenceContext::new(referencePath)?;
            let called=(|| {
                // A Spark shard owns its call interval. Query its padded span for
                // reads without emitting additional records for that padding.
                let groups: Box<dyn Iterator<Item = _> + '_> = if let Some(plan) = &shardPlan {
                    Box::new(plan.intervalShards().iter().map(|shard| {
                        (std::slice::from_ref(shard.getInterval()), Some(shard.getPaddedSpan()))
                    }))
                } else {
                    Box::new(groupIntervalsByContig(&intervals).map(|group| (group, None)))
                };
                for (group, shardPadding) in groups {
                    let spans=getIntervalsWithFlanks(group,0,header.getSequenceDictionary())?;
                    let paddedSpans=if let Some(padded) = shardPadding {
                        vec![padded.clone()]
                    } else {
                        getIntervalsWithFlanks(group,regionArgs.assemblyRegionPadding,header.getSequenceDictionary())?
                    };
                    let input=crate::assembly_region_walker_native::readsForShard(&mut reads, &header, &paddedSpans)?;
                    let transformed=filters.getTransformedReadStream(input,warn);
                    let shared=transformed.map(|r|r.map(Rc::new));
                    let downsampler=crate::assembly_region_walker_native::createDownsampler(&regionArgs,&header,deterministic)?;
                    let input:Box<dyn Iterator<Item=HtsResult<Rc<SAMRecord>>>+'_>=if let Some(sampler)=downsampler {
                        let mut pull=crate::utils::withRandomGenerator(|random|crate::push_to_pull_iterator_native::PushToPullIterator::new(shared,sampler,random))?;
                        Box::new(std::iter::from_fn(move ||pull.hasNext().then(||crate::utils::withRandomGenerator(|random|pull.next(random)))))
                    } else {Box::new(shared)};
                    let mut activityReference=ReferenceContext::new(referencePath)?;
                    let shard=(|| {
                        let mut activityWarn=warn;
                        let evaluator=HaplotypeCallerActivityEvaluator {genotypers:&mut activeGenotypers,ploidyRegions:&ploidyRegions,
                            referenceConfidenceModel:&mut activityModel,assumedSingleSample,minBaseQualityScore:callerArgs.minBaseQualityScore,
                            activeRegionAltMultiplier:altMultiplier,warn:&mut activityWarn};
                        let mut hasForcedAllele=|locus:&crate::simple_interval::SimpleInterval| {
                            let mut source=alleles.borrow_mut();
                            if let Some(source)=source.as_mut() {
                                Ok(source.getValues(locus.getContig(),locus.getStart(),locus.getEnd(),1000)?
                                    .any(|vc| forceCallFiltered || !vc.isFiltered()))
                            } else {Ok(false)}
                        };
                        let mut activityAlleles:ActivityAlleles<'_>=&mut hasForcedAllele;
                        let mut regions=AssemblyRegionIterator::fromSharedReads(&spans,input,header.clone(),Some(&mut activityReference),Some(&mut activityAlleles),evaluator,&regionArgs,shardPlan.is_none())?;
                        while regions.hasNext() {
                            let view=regions.tryNext()?;
                            let span=view.getSpan().clone();let padded=view.getPaddedSpan().clone();
                            let active=view.isActive()||regionArgs.forceActive;
                            if let Some(out)=regionOut.as_mut() {crate::assembly_region_walker_native::writeAssemblyRegion(out,&span,active).map_err(writerError)?;}
                            let records=view.getReads().iter().map(|r|r.as_ref().clone()).collect();
                            let mut region=AssemblyRegionReads {paddedSpan:&padded,reads:records,hardClippedPileupReads:vec![],finalized:false};
                            let preparation=RegionPreparation {span:&span,isActive:active,readsHeader:&header,sampleNameToUse:selected.sampleNameToUse,
                                justDetermineActiveRegions:enabled(&args,"just-determine-active-regions",false),forceCallFiltered};
                            let query_alleles = || {
                                let mut source=alleles.borrow_mut();
                                source.as_mut().map_or(Ok(Vec::new()),|source|
                                    source.getValues(padded.getContig(),padded.getStart(),padded.getEnd(),1000)
                                        .map(|records|records.cloned().collect()))
                            };
                            #[cfg(feature = "gkl-bgzf")]
                            let decision = if let Some(options) = checkpoint.as_ref() {
                                use crate::ramped_haplotype_caller_engine::RampedHaplotypeCallerEngine as Engine;
                                Engine::logCallRegion(options, &preparation, &region.reads, info)?;
                                let decision = Engine::prepare(&preparation, &mut region.reads, || Ok(vec![]), query_alleles)?;
                                if matches!(&decision, RegionDecision::Assemble { .. }) {
                                    if let Some(archive) = ramps.as_mut().and_then(|r| r.preAssemblerOffRamp.as_mut()) {
                                        archive.add(&span, None, None, None)?;
                                        continue;
                                    }
                                }
                                decision
                            } else {
                                preparation.prepareCallRegion(&mut region.reads, || Ok(vec![]), query_alleles)?
                            };
                            #[cfg(not(feature = "gkl-bgzf"))]
                            let decision = preparation.prepareCallRegion(&mut region.reads, || Ok(vec![]), query_alleles)?;
                            let mut graphs=crate::base_vertex::GraphContext::default();
                            let assembled=preparation.callRegionWithEventOutput(decision,&mut region,&samples,&assemblyOptions,&mut reference,&padded,&assembler,&trimmer,&mut graphs,||Ok((vec![],vec![])),warn,eventOutput.as_mut())?;
                            let output=match assembled {
                                AssembledRegion::Genotype(mut input)=>{
                                    let called=input.genotypeOrdinaryWithBam(&mut hmm,&callerArgs,&mut caller,&samples,&ploidy,mnp,&BTreeSet::new(),&genotypingOptions,&mut annotations,&mut warn,
                                        bam.as_deref_mut().map(|writer| (writer, assemblyOptions.disableOptimizations)))?;
                                    if emit {
                                        let options=OrdinaryReferenceConfidenceOptions {sample:assumedSingleSample.expect("reference confidence requires one sample"),ploidy:init.samplePloidy,
                                            mappingQualityThreshold:mq,keepRG:args.get("keep-rg"),useSoftClippedBases:!callerArgs.dontUseSoftClippedBases,indelInformativeDepthIndelSize:indelSize};
                                        input.referenceConfidenceOrdinary(&called,&mut referenceModel,&mut snps,&mut reference,&options).map_err(confidenceFailure)?
                                    } else {called.calls}
                                },
                                AssembledRegion::ReferenceModelForNoVariation{needsFinalization,..}=>{
                                    if emit {referenceModelForNoVariationWithFinalization(&mut referenceModel,&mut snps,&mut reference,
                                        NoVariationRegion {region:&mut region,header:&header,span:&span,sample:assumedSingleSample.expect("reference confidence requires one sample"),
                                            ploidy:init.samplePloidy,mappingQualityThreshold:mq,keepRG:args.get("keep-rg"),indelInformativeDepthIndelSize:indelSize,finalization:&finalization},needsFinalization,true).map_err(confidenceFailure)?}
                                    else {Vec::new()}
                                },
                                AssembledRegion::NoCalls=>Vec::new(),
                            };
                            for vc in output {writer.add(vc)?;}
                        }
                        Ok(())
                    })();
                    let close=activityReference.close();
                    shard.and(close)?;
                }
                Ok(())
            })();
            let close=reference.close();
            called.and(close)
        })();
        traversal.and(writer.close())
        });
        let events = eventOutput.map_or(Ok(()), |writer| writer.close());
        let histograms = assembler.printDebugHistograms();
        written.and(events).and(histograms)
        })();
        #[cfg(feature = "gkl-bgzf")]
        if let Some(engine) = ramps {
            return produced.and(engine.tearRamps());
        }
        produced
    })();
    let close=reads.close();
    result.and(close)
    })();
    let featureClose=alleles.get_mut().as_mut().map_or(Ok(()),|source|
        source.reader.close().map_err(crate::variant_walker::native::user));
    let annotationClose=annotationEngine.close();
    featureResult.and(featureClose).and(annotationClose)
    }))
}

#[cfg(test)]
mod command_tests {
    use super::*;

    fn raw(fields: &[&str]) -> Vec<String> {
        fields.iter().map(|s| (*s).to_owned()).collect()
    }

    #[test]
    fn bind_assembly_arguments_and_preserve_repeated_kmers() {
        for caller in [FileCaller::Ordinary, FileCaller::Spark] {
            let fields = specs(caller);
            let parser = CommandLineArgumentParser::new(&fields);
            let argv = raw(&[
                "-R", "ref.fa", "-I", "in.bam", "-O", "out.vcf",
                "--kmer-size", "21", "--kmer-size", "11",
                "--allow-non-unique-kmers-in-ref", "true", "--dont-increase-kmer-sizes-for-cycles",
                "--num-pruning-samples", "2", "--min-dangling-branch-length", "6",
                "--max-num-haplotypes-in-population", "3", "--min-pruning", "8",
                "--adaptive-pruning", "true", "--adaptive-pruning-initial-error-rate", "0.02",
                "--pruning-lod-threshold", "3.5", "--pruning-seeding-lod-threshold", "8.1",
                "--max-unpruned-variants", "2", "--enable-legacy-graph-cycle-detection",
                "--num-matching-bases-in-dangling-end-to-recover", "6",
                "--do-not-recover-dangling-branches", "true", "--recover-all-dangling-branches",
                "--recover-dangling-heads", "false",
                "--haplotype-debug-histogram-output", "counts.txt",
            ]);
            let parsed = parser.parseArgumentsWithPlugins(&argv, |_| Ok(())).unwrap();
            let mut args = AssemblyBasedCallerArgumentCollection::default();
            bindAssemblyOptions(&parsed, &mut args).unwrap();
            let hc = &args.assemblerArgs;
            assert!(hc.useAdaptivePruning && hc.doNotRecoverDanglingBranches);
            let a = &hc.assemblerArgs;
            assert_eq!(a.kmerSizes, [21, 11]);
            assert!(a.dontIncreaseKmerSizesForCycles && a.allowNonUniqueKmersInRef);
            assert!(a.enableLegacyGraphCycleDetection && a.recoverAllDanglingBranches);
            assert_eq!((a.numPruningSamples, a.minDanglingBranchLength, a.minPruneFactor), (2, 6, 8));
            assert_eq!((a.maxNumHaplotypesInPopulation, a.maxUnprunedVariants), (3, 2));
            assert_eq!(a.minMatchingBasesToDanglingEndRecovery, 6);
            assert_eq!(a.initialErrorRateForPruning, 0.02);
            assert_eq!((a.pruningLogOddsThreshold, a.pruningSeedingLogOddsThreshold), (3.5, 8.1));
            let engine = args.createReadThreadingAssembler().unwrap();
            assert_eq!(engine.kmerSizes, [11, 21]);
            assert_eq!(engine.debugOutput.as_ref().unwrap().graphHaplotypeHistogramPath, std::path::Path::new("counts.txt"));
            assert!(!usage(caller, &fields, false).contains("haplotype-debug-histogram-output"));
            assert!(usage(caller, &fields, true).contains("haplotype-debug-histogram-output"));
            assert!(!usage(caller, &fields, false).contains("debug-assembly-variants-out"));
            assert!(usage(caller, &fields, true).contains("debug-assembly-variants-out"));
            assert_eq!(engine.pruneFactor, 0);
            assert!(!engine.pruneBeforeCycleCounting);
            assert!(engine.recoverAllDanglingBranches && engine.recoverDanglingBranches);
        }
    }

    #[test]
    fn invalid_pruning_threshold_fails_before_input_access() {
        let error = runOrdinary(&raw(&["-R", "ref.fa", "-I", "absent.bam", "-O", "out.vcf",
            "--pruning-lod-threshold", "invalid"])).unwrap_err();
        assert_eq!(error.0, 1);
        assert_eq!(error.1, "Argument pruning-lod-threshold has a bad value: invalid. Failure constructing 'Double' from the string 'invalid'.");
    }

    #[test]
    fn conflicting_assembly_options_do_not_create_or_truncate_output() {
        use std::fs;
        use std::time::{SystemTime, UNIX_EPOCH};
        let stamp = SystemTime::now().duration_since(UNIX_EPOCH).unwrap().as_nanos();
        let dir = std::env::temp_dir().join(format!("rugatk-hc-{}-{stamp}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let reference = dir.join("ref.fa");
        let reads = dir.join("input.sam");
        let output = dir.join("calls.vcf");
        let header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:20\tLN:16\n";
        fs::write(&reference, ">20\nACGTTAGCATGCTAGT\n").unwrap();
        fs::write(dir.join("ref.fa.fai"), "20\t16\t4\t16\t17\n").unwrap();
        fs::write(dir.join("ref.dict"), header).unwrap();
        fs::write(&reads, format!("{header}@RG\tID:rg\tSM:sample\tPL:ILLUMINA\n")).unwrap();
        let args = raw(&[
            "-R", reference.to_str().unwrap(), "-I", reads.to_str().unwrap(),
            "-O", output.to_str().unwrap(), "--linked-de-bruijn-graph", "true",
            "--disable-artificial-haplotype-recovery", "true",
            "--pair-hmm-implementation", "LOGLESS_CACHING",
        ]);
        for existing in [false, true] {
            if existing {
                fs::write(&output, b"unchanged").unwrap();
            }
            let error = runOrdinary(&args).unwrap_err();
            let (code, message) = (error.0, error.1);
            assert_eq!(code, 2, "{message}");
            assert!(message.contains("--experimental-dangling-branch-recover"), "{message}");
            assert!(!dir.join("calls.vcf.idx").exists());
            if existing {
                assert_eq!(fs::read(&output).unwrap(), b"unchanged");
            } else {
                assert!(!output.exists());
            }
        }
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn spark_shard_arguments_are_scoped_to_the_spark_command() {
        let fields = specs(FileCaller::Spark);
        let parser = CommandLineArgumentParser::new(&fields);
        let argv = raw(&["-I", "unopened.bam", "-R", "unused.fa", "-O", "calls.vcf",
                         "--read-shard-size", "113", "--read-shard-padding", "21",
                         "--spark-master", "local[2]", "-OVI", "false"]);
        let args = parser.parseArgumentsWithPlugins(&argv, |_| Ok(())).unwrap();
        assert_eq!(args.get("read-shard-size"), Some("113"));
        assert_eq!(args.get("read-shard-padding"), Some("21"));
        assert_eq!(args.get("create-output-variant-index"), Some("false"));
        assert!(crate::haplotype_caller_spark::validateOptions(&args).is_ok());
        let ordinary = specs(FileCaller::Ordinary);
        assert!(!ordinary.iter().any(|f| f.name == "read-shard-size"));
        assert!(run_file(FileCaller::Spark, &raw(&["--help"])).is_ok());
    }

    #[test]
    fn parser_drives_help_and_hides_experimental_fields() {
        let fields = specs(FileCaller::Ordinary);
        let normal = usage(FileCaller::Ordinary, &fields, false);
        let complete = usage(FileCaller::Ordinary, &fields, true);
        for key in ["input", "output", "reference"] {
            assert!(fields.iter().any(|f| f.name == key && f.required));
        }
        assert!(normal.contains("--emit-ref-confidence,-ERC"));
        assert!(normal.contains("--linked-de-bruijn-graph"));
        assert!(!normal.contains("--disable-artificial-haplotype-recovery"));
        assert!(complete.contains("--disable-artificial-haplotype-recovery"));
        let parser = CommandLineArgumentParser::new(&fields);
        for (value, expected) in [("true", true), ("false", false)] {
            let input = raw(&["-R", "ref.fa", "-I", "reads.bam", "-O", "out.vcf", "--linked-de-bruijn-graph", value]);
            let args = parser.parseArgumentsWithPlugins(&input, |_| Ok(())).unwrap();
            assert_eq!(enabled(&args, "linked-de-bruijn-graph", false), expected);
        }
        assert!(!normal.contains("--kmer-length-for-read-error-correction"));
        assert!(complete.contains("--kmer-length-for-read-error-correction"));
        assert!(!complete.contains("--off-ramp-type"));
        assert!(!FileCaller::Ordinary.deterministic());
        assert!(runOrdinary(&raw(&["--help"])).is_ok());
        assert!(runOrdinary(&raw(&["-h", "--showHidden"])).is_ok());
        assert_eq!(runOrdinary(&raw(&["--help", "false"])).unwrap_err().0, 1);
        assert_eq!(runOrdinary(&raw(&["--help", "--bad-option"])).unwrap_err().0, 1);
        assert_eq!(runOrdinary(&raw(&["--off-ramp-type", "NONE"])).unwrap_err().0, 1);
    }

    #[cfg(feature = "gkl-bgzf")]
    #[test]
    fn ramp_requests_do_not_fall_through_to_the_ordinary_caller() {
        let mode = FileCaller::Ramped;
        assert!(mode.deterministic());
        assert!(usage(mode, &specs(mode), true).contains("--off-ramp-file"));
        assert!(run_file(mode, &raw(&["-h"])).is_ok());
        for (flag, value, code) in [
            ("--on-ramp-type", "POST_FILTER_ON", 69),
            ("--off-ramp-type", "PRE_FILTER_OFF", 69),
            ("--off-ramp-type", "unknown", 1),
        ] {
            let result = run_file(mode, &raw(&["-R", "ref.fa", "-I", "reads.bam", "-O", "out.vcf", flag, value]));
            let error = result.unwrap_err();
            assert_eq!(error.0, code);
            assert!(error.1.contains(value));
        }
    }

    #[cfg(feature = "gkl-bgzf")]
    #[test]
    fn preassembly_checkpoint_binds_only_to_ramped_caller() {
        use crate::ramped_haplotype_caller_argument_collection::OffRampTypeEnum;
        let fields = specs(FileCaller::Ramped);
        let parser = CommandLineArgumentParser::new(&fields);
        let params = |dest: &str| raw(&["-R", "ref.fa", "-I", "in.bam", "-O", "out.vcf",
            "--off-ramp-type", "PRE_ASSEMBLER_OFF", "--off-ramp-file", dest]);
        let args = parser.parseArguments(&params("regions.zip")).unwrap();
        let ramp = crate::ramped_haplotype_caller::bind(&args).unwrap();
        assert_eq!(ramp.offRampType, Some(OffRampTypeEnum::PRE_ASSEMBLER_OFF));
        assert_eq!(ramp.offRampFile.as_deref(), Some(Path::new("regions.zip")));
        for dest in ["in.bam", "ref.fa", "out.vcf"] {
            let args = parser.parseArguments(&params(dest)).unwrap();
            assert_eq!(crate::ramped_haplotype_caller::bind(&args).unwrap_err().0, 1);
        }
    }
}

//! HaplotypeCaller arguments for the local AssemblyRegionWalker.
#![allow(non_snake_case)]
use super::{
    caller_arguments::{self, decimal, integer, HaplotypeCallerArgumentCollection},
    native_input::{validateAndResolvePlugins, ReadFilters},
};
use crate::{
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    command_line_program_native::{checkedTempPath, withVerbosity},
    config_factory_native::{self as config, GATK_CONFIG_FILE_OPTION},
    failure::{Failure, HtsResult},
    feature_input::FeatureInput,
    haplotype_bam_writer_native::WriterType,
    gkl_bgzf::{with_temp_path, Level},
    read_walker_native::{filter_options, sam::sam_specs},
    sharding_vcf_writer_native::maxVariantsPerShard,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

pub(crate) struct Arguments<'a> {
    pub assemblyRegionArgs: AssemblyRegionArgumentCollection,
    pub hcArgs: HaplotypeCallerArgumentCollection,
    pub mode: &'static str,
    pub bamWriterType: Option<WriterType>,
    pub assemblyStateOutput: Option<Box<HtsPath>>,
    pub pairHmmResultsFile: Option<Box<HtsPath>>,
    pub contaminationFraction: f64,
    pub contaminationFile: Option<std::path::PathBuf>,
    pub annotations: Vec<&'static str>,
    pub supportVariants: Option<FeatureInput<'a>>,
    pub numRefIfMissing: i32,
    pub alleles: Option<FeatureInput<'a>>,
    pub forceCallFiltered: bool,
    pub(super) readFilters: Option<ReadFilters<'a>>,
}

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("min-assembly-region-size", "", false, false),
    Spec::new("max-assembly-region-size", "", false, false),
    Spec::new("assembly-region-padding", "", false, false),
    Spec::new("max-reads-per-alignment-start", "", false, false),
    Spec::new("active-probability-threshold", "", false, false),
    Spec::new("max-prob-propagation-distance", "", false, false),
    Spec::new("force-active", "", true, false),
    Spec::new("padding-around-indels", "", false, false),
    Spec::new("padding-around-snps", "", false, false),
    Spec::new("padding-around-strs", "", false, false),
    Spec::new("enable-legacy-assembly-region-trimming", "", true, false),
    Spec::new("max-extension-into-assembly-region-padding-legacy", "", false, false),
    Spec::new("annotation", "A", false, true),
    Spec::new("annotations-to-exclude", "AX", false, true),
    Spec::new("annotation-group", "G", false, true),
    Spec::new("disable-tool-default-annotations", "disable-tool-default-annotations", true, false),
    Spec::new("create-output-variant-index", "OVI", true, false),
    Spec::new("assembly-region-out", "", false, false),
    Spec::new("bam-writer-type", "", false, false),
    Spec::new("alm-path", "", false, false),
    Spec::new("alm-interval", "", false, false),
    Spec::new("debug-assembly-region-state", "", false, false).taggable(),
    Spec::new("debug-assembly-variants-out", "", false, false),
    Spec::new("haplotype-debug-histogram-output", "", false, false),
    Spec::new("pair-hmm-results-file", "", false, false).taggable(),
    Spec::new("enable-all-annotations", "", true, false),
    Spec::new("sequence-dictionary", "sequence-dictionary", false, false).taggable(),
    Spec::new("seconds-between-progress-updates", "seconds-between-progress-updates", false, false),
    Spec::new("create-output-variant-md5", "OVM", true, false),
    Spec::new("max-variants-per-shard", "", false, false),
    Spec::new("sites-only-vcf-output", "", true, false),
    Spec::new("lenient", "LE", true, false),
    Spec::new("cloud-prefetch-buffer", "CPB", false, false),
    Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
    Spec::new("gcs-max-retries", "gcs-retries", false, false),
    Spec::new("gcs-project-for-requester-pays", "", false, false),
    Spec::new(GATK_CONFIG_FILE_OPTION, "", false, false),
    Spec::new("population-callset", "population", false, false).taggable(),
    Spec::new("num-reference-samples-if-no-call", "", false, false),
    Spec::new("alleles", "", false, false).taggable(),
    Spec::new("force-call-filtered-alleles", "genotype-filtered-alleles", true, false),
    Spec::new("dragen-mode", "", true, false),
    Spec::new("dragen-378-concordance-mode", "", true, false),
    Spec::new("flow-mode", "", false, false),
    Spec::new("flow-filter-alleles", "", true, false),
    Spec::new("likelihood-calculation-engine", "", false, false),
    Spec::new("transform-dragen-mapping-quality", "", true, false),
    Spec::new("apply-bqd", "", true, false),
    Spec::new("apply-frd", "", true, false),
    Spec::new("pileup-detection", "", true, false),
    Spec::new("dragstr-params-path", "", false, false).taggable(),
    Spec::new("contamination-fraction-to-filter", "contamination", false, false),
    Spec::new("contamination-fraction-per-sample-file", "contamination-file", false, false),
];

fn specifications(bindRequiredInput: bool) -> Vec<Spec<'static>> {
    let mut specs = sam_specs(true, OPTIONS);
    specs.extend_from_slice(caller_arguments::ARGUMENTS);
    specs.extend(caller_arguments::SMITH_WATERMAN_ARGUMENTS.into_iter().flatten()
        .map(|key| Spec::new(key, "", false, false)));
    for spec in &mut specs {
        match spec.name {
            // Scalar presence is checked after descriptor resolution. For
            // collections Barclay also disallows null at binding time.
            "output" | "reference" => {
                spec.taggable = true;
                spec.required = false;
            }
            "input" => {
                spec.taggable = true;
                spec.required = bindRequiredInput;
            }
            "read-index" | "dbsnp" | "comparison" | "tmp-dir" => spec.taggable = true,
            "add-output-sam-program-record" | "add-output-vcf-command-line" => spec.short = spec.name,
            _ => {}
        }
    }
    if let Some(names) = config::restrictedReadFilters() {
        specs.retain(|arg| filter_options::native::isAvailable(&names, arg.name));
    }
    specs
}

fn walkerArguments(args: &ParsedArguments<'_>) -> HtsResult<AssemblyRegionArgumentCollection> {
    let mut ar = AssemblyRegionArgumentCollection::default();
    ar.minAssemblyRegionSize = integer(args, "min-assembly-region-size", ar.minAssemblyRegionSize)?;
    ar.maxAssemblyRegionSize = integer(args, "max-assembly-region-size", ar.maxAssemblyRegionSize)?;
    ar.assemblyRegionPadding = integer(args, "assembly-region-padding", ar.assemblyRegionPadding)?;
    ar.maxReadsPerAlignmentStart = integer(args, "max-reads-per-alignment-start", ar.maxReadsPerAlignmentStart)?;
    ar.activeProbThreshold = decimal(args, "active-probability-threshold", ar.activeProbThreshold)?;
    ar.maxProbPropagationDistance = integer(args, "max-prob-propagation-distance", ar.maxProbPropagationDistance)?;
    ar.forceActive = args.get("force-active") == Some("true");
    ar.indelPaddingForGenotyping = integer(args, "padding-around-indels", ar.indelPaddingForGenotyping)?;
    ar.snpPaddingForGenotyping = integer(args, "padding-around-snps", ar.snpPaddingForGenotyping)?;
    ar.strPaddingForGenotyping = integer(args, "padding-around-strs", ar.strPaddingForGenotyping)?;
    ar.enableLegacyAssemblyRegionTrimming = args.get("enable-legacy-assembly-region-trimming") == Some("true");
    ar.maxExtensionIntoRegionPadding = integer(args, "max-extension-into-assembly-region-padding-legacy", ar.maxExtensionIntoRegionPadding)?;
    // Validate only after GATKTool has initialized the inputs and dictionaries.
    Ok(ar)
}

fn unsupported(key: &str) -> Failure {
    Failure(69, format!("Native HaplotypeCaller cannot yet honor --{key}"))
}

fn enumError(key: &str, value: &str, kind: &str, allowed: &str) -> Failure {
    Failure(1, format!(
        "Argument {key} has a bad value: {value}. '{value}' is not a valid value for {kind}. Allowed values are Possible values: {{{allowed}}} "
    ))
}

fn customCommandLineValidation(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let enabled = |key: &str| args.get(key) == Some("true");
    let dragen = enabled("dragen-mode") || enabled("dragen-378-concordance-mode");
    let flow = args.get("flow-mode").is_some_and(|v| v != "NONE");
    if dragen && flow {
        return Err(user("dragen mode and flow mode can't be both specified"));
    }
    // Never run the ordinary caller with partially applied mode overrides.
    for key in [
        "dragen-mode", "dragen-378-concordance-mode", "flow-filter-alleles",
        "apply-bqd", "apply-frd", "pileup-detection",
        "enable-all-annotations",
    ] {
        if enabled(key) {
            return Err(unsupported(key));
        }
    }
    if flow {
        return Err(unsupported("flow-mode"));
    }
    if args.get("likelihood-calculation-engine").is_some_and(|v| v != "PairHMM") {
        return Err(unsupported("likelihood-calculation-engine"));
    }
    let key = "dragstr-params-path";
    if args.get(key).is_some_and(|v| v != "null"
        || args.tags(key).first().is_some_and(Option::is_some))
    {
        return Err(unsupported(key));
    }
    if let Some(field) = config::firstNonDefaultSetting() {
        return Err(Failure(69, format!("Native HaplotypeCaller cannot yet honor non-default {field}")));
    }
    Ok(())
}

fn feature<'a>(args: &'a ParsedArguments<'_>, key: &str) -> HtsResult<Option<FeatureInput<'a>>> {
    let Some(raw) = args.get(key) else { return Ok(None); };
    let tag = args.tags(key).first().and_then(Option::as_deref);
    if raw == "null" && tag.is_none() { return Ok(None); }
    let input = FeatureInput::from_argument(raw, tag)?;
    if !input.asHtsPath().getScheme().eq_ignore_ascii_case("file") {
        return Err(unsupported(key));
    }
    Ok(Some(input))
}

// GATKPath arguments are constructed during binding. The streams themselves
// are only opened by the corresponding engine constructors.
fn diagnosticPath(args: &ParsedArguments<'_>, key: &str) -> HtsResult<Option<Box<HtsPath>>> {
    let Some(raw) = args.get(key) else { return Ok(None); };
    if raw == "null" && !args.tags(key).first().is_some_and(Option::is_some) {
        return Ok(None);
    }
    HtsPath::new(raw).map(Box::new).map(Some).map_err(|_| Failure(1, format!(
        "Argument {key} has a bad value: {raw}. Failure constructing 'GATKPath' from the string '{raw}'."
    )))
}

fn parse<'a>(args: &'a ParsedArguments<'_>) -> HtsResult<Arguments<'a>> {
    let hcArgs = HaplotypeCallerArgumentCollection::new(args)?;
    let assemblyStateOutput = diagnosticPath(args, "debug-assembly-region-state")?;
    let pairHmmResultsFile = diagnosticPath(args, "pair-hmm-results-file")?;
    let bamWriterType = match args.get("bam-writer-type").unwrap_or("CALLED_HAPLOTYPES") {
        "ALL_POSSIBLE_HAPLOTYPES" => Some(WriterType::ALL_POSSIBLE_HAPLOTYPES),
        "CALLED_HAPLOTYPES" => Some(WriterType::CALLED_HAPLOTYPES),
        "NO_HAPLOTYPES" => Some(WriterType::NO_HAPLOTYPES),
        "CALLED_HAPLOTYPES_NO_READS" => Some(WriterType::CALLED_HAPLOTYPES_NO_READS),
        "null" => None,
        v => return Err(enumError(
            "bam-writer-type", v, "WriterType",
            "ALL_POSSIBLE_HAPLOTYPES, CALLED_HAPLOTYPES, NO_HAPLOTYPES, CALLED_HAPLOTYPES_NO_READS",
        )),
    };
    let mode = match args.get("emit-ref-confidence").unwrap_or("NONE") {
        "NONE" => "NONE",
        // Java only tests != NONE and == GVCF. Keep the supplied null
        // in ParsedArguments for the VCF command line.
        "BP_RESOLUTION" | "null" => "BP_RESOLUTION",
        "GVCF" => "GVCF",
        v => return Err(enumError(
            "emit-ref-confidence", v, "ReferenceConfidenceMode", "NONE, BP_RESOLUTION, GVCF",
        )),
    };
    if let Some(v) = args.get("flow-mode") {
        if !matches!(v, "NONE" | "STANDARD" | "ADVANCED" | "null") {
            return Err(enumError("flow-mode", v, "FlowMode", "NONE, STANDARD, ADVANCED"));
        }
    }
    if let Some(v) = args.get("likelihood-calculation-engine") {
        if !matches!(v, "PairHMM" | "FlowBased" | "FlowBasedHMM" | "null") {
            return Err(enumError(
                "likelihood-calculation-engine", v, "Implementation", "PairHMM, FlowBased, FlowBasedHMM",
            ));
        }
    }
    let contaminationFraction = decimal(args, "contamination-fraction-to-filter", 0.0)?;
    let contaminationFile = args.get("contamination-fraction-per-sample-file")
        .filter(|file| *file != "null")
        .map(rupicard_jdk::java::io::file::file_name)
        .map(std::path::PathBuf::from);
    let supportVariants = feature(args, "population-callset")?;
    let numRefIfMissing = integer(args, "num-reference-samples-if-no-call", 0)?;
    let alleles = feature(args, "alleles")?;
    // A separate boolean controls FILTER eligibility at both the activity
    // locus and the padded assembly region. A bare --alleles keeps it false.
    let forceCallFiltered = args.get("force-call-filtered-alleles") == Some("true");
    let assemblyRegionArgs = walkerArguments(args)?;
    // Bind the inherited shard limit. HC uses the engine's own writer and
    // does not apply GATKTool's shard limit to the output.
    maxVariantsPerShard(args.get("max-variants-per-shard"))?;
    for key in ["cloud-prefetch-buffer", "cloud-index-prefetch-buffer", "gcs-max-retries"] {
        integer(args, key, 0)?;
    }
    decimal(args, "seconds-between-progress-updates", 10.)?;
    let (filters, annotations) = validateAndResolvePlugins(args, || {
        let annotations = super::makeVariantAnnotations(args, mode != "NONE")?;
        if args.has("dragen-mode") && args.has("dragen-378-concordance-mode") {
            return Err(Failure(1,
                "Argument 'dragen-mode' cannot be used in conjunction with argument(s) dragen-378-concordance-mode".into(),
            ));
        }
        // NamedArgumentDefinition.validateValues checks scalar presence,
        // including an explicitly supplied null, and collection contents.
        for name in ["output", "input", "reference"] {
            if args.get(name).is_none() {
                return Err(Failure(1, format!("Argument {name} was missing: Argument '{name}' is required")));
            }
        }
        Ok(annotations)
    })?;
    let readFilters = Some(filters);
    customCommandLineValidation(args)?;
    Ok(Arguments {
        assemblyRegionArgs, hcArgs, mode, annotations, supportVariants, numRefIfMissing,
        alleles, forceCallFiltered, bamWriterType, contaminationFraction, contaminationFile,
        readFilters, assemblyStateOutput, pairHmmResultsFile,
    })
}

fn run(argv: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    // Only a direct null operand, or a response file that could contain
    // one, requires the parser's early collection-null check. A line in
    // an expanded .list or .args is a literal input even if spelled "null".
    let mut bindRequiredInput = false;
    let mut tokens = Vec::with_capacity(argv.len());
    for arg in argv {
        let raw = arg.as_ref().to_str().ok_or("Invalid UTF-8 argument")?;
        bindRequiredInput |= matches!(raw, "null" | "-arguments_file" | "--arguments_file");
        tokens.push(raw.to_owned());
    }
    let _config = config::initializeConfigurationsFromCommandLineArgs(&tokens)?;
    let specs = specifications(bindRequiredInput);
    let deferred;
    let args = match CommandLineArgumentParser::new(&specs).parseArguments(&tokens) {
        // RuPicard currently checks both an explicit null and an absent
        // collection under one required flag. Only a missing/empty input
        // needs the second pass to defer that error until after plugins.
        // A literal null in an argument list or a tagged path is not a reset.
        Err(e) if bindRequiredInput && e.class_name.ends_with("$MissingArgument")
            && e.message == "Argument input was missing: Argument 'input' is required" =>
        {
            deferred = specifications(false);
            CommandLineArgumentParser::new(&deferred).parseArguments(&tokens)
        }
        result => result,
    }.map_err(|e| Failure(1, e.to_string()))?;
    if args.get("help") == Some("true") {
        return Err(unsupported("help"));
    }
    if args.get("version") == Some("true") {
        crate::main_program::printVersionInfo();
        return Ok(());
    }
    withVerbosity(args.get("verbosity"), || {
        for warning in &args.warnings {
            crate::gatk_annotation_plugin_native::warnArgument(warning);
        }
        // Read filters borrow plugin values from this parsed command. Hold
        // the binding through traversal and validate it just once, before
        // CommandLineProgram checks the temporary directory.
        let bound = parse(&args)?;
        let temp = checkedTempPath(args.get("tmp-dir"))?;
        with_temp_path(
            Level::Launcher,
            args.get("use-jdk-deflater") == Some("true"),
            temp.as_deref(),
            || super::run_native(&args, bound),
        )
    })
}

pub(crate) fn run_os(argv: &[impl AsRef<OsStr>]) -> ExitCode {
    report(run(argv).map_err(|mut error| {
        // Engine failures retain the Java exception class for Spark. The
        // standalone Main decorates only the command-line exception message.
        if error.0 == 1 {
            const BAD_VALUE: &str = "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue: ";
            if error.1.starts_with(BAD_VALUE) {
                error.1.replace_range(..BAD_VALUE.len(), "");
            }
        }
        error
    }))
}

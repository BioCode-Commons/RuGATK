//! Native ReblockGVCF command, argument order and input lifetime.
#![allow(non_snake_case)]
use super::{native_header, run_native, Options, DEFAULT_GQ_BANDS};
use crate::{
    apply_bqsr_unique_arguments::integer,
    command_line_program_native::infoEnabled,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_annotation_argument_collection::GATKAnnotationArgumentCollection,
    gatk_annotation_plugin_native as descriptor,
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_calculation_argument_collection::*,
    genotype_gvcfs_header_native::GenotypeAnnotations,
    genotype_gvcfs_native::{establishFlowOrder, makeVariantAnnotations, validateFounders},
    interval_filtering_vcf_writer_native::{IntervalFilteringVcfWriter, Mode},
    joint_arguments::dbsnp_argument_collection::{ARGUMENT as DBSNP, DBSNP_LONG_NAME},
    multi_variant_input_argument_collection::VARIANT,
    multi_variant_walker_native::MultiVariantWalker,
    queryname_sam::getCommandLineWithPlugins,
    read_walker_native::ReadsPathDataSource,
    reference_context_native::ReferenceContext,
    sharding_vcf_writer_native::maxVariantsPerShard,
    update_vcf_sequence_dictionary_native::getMasterSequenceDictionary,
    variant_annotator_engine_native::InfoFieldAnnotation,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, featureTagName, run_with_tool_usage, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::{variantcontext::writer::VariantContextWriter, vcf::VCFReader},
};
use rupicard_barclay::argparser::{
    command_line_argument_parser::{ArgumentSpec as Spec, ParsedArguments},
    tagged_argument_parser::ParsedArgument,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const BANDS: &str = "gvcf-gq-bands";
const RGQ: &str = "rgq-threshold-to-no-call";
const TREE: &str = "tree-score-threshold-to-no-call";
const MODE: &str = "variant-output-filtering";
const AS_GROUP: &str = "AS_StandardAnnotation";

// ReblockGVCF declares the genotype argument collection immediately after
// output. Barclay also uses this order to render the command in the VCF.
const SPECIFIC: &[(Spec<'static>, Option<&str>)] = &[
    (Spec::new("output", "O", false, false).required().taggable(), None),
    (Spec::new(USE_POSTERIORS_TO_CALCULATE_QUAL_LONG_NAME, "gp-qual", true, false), Some("false")),
    (Spec::new("dont-use-dragstr-priors", "", true, false), Some("false")),
    (Spec::new("use-new-qual-calculator", "new-qual", true, false), Some("true")),
    (Spec::new("annotate-with-num-discovered-alleles", "", true, false), Some("false")),
    (Spec::new("heterozygosity", "", false, false), Some("0.001")),
    (Spec::new("indel-heterozygosity", "", false, false), Some("1.25E-4")),
    (Spec::new("heterozygosity-stdev", "", false, false), Some("0.01")),
    (Spec::new(CALL_CONFIDENCE_LONG_NAME, CALL_CONFIDENCE_SHORT_NAME, false, false), Some("30.0")),
    (Spec::new(MAX_ALTERNATE_ALLELES_LONG_NAME, "", false, false), Some("6")),
    (Spec::new(MAX_GENOTYPE_COUNT_LONG_NAME, "", false, false), Some("1024")),
    (Spec::new(SAMPLE_PLOIDY_LONG_NAME, SAMPLE_PLOIDY_SHORT_NAME, false, false), Some("2")),
    (Spec::new(SUPPORTING_CALLSET_LONG_NAME, SUPPORTING_CALLSET_SHORT_NAME, false, false).taggable(), None),
    (Spec::new(NUM_REF_SAMPLES_LONG_NAME, "", false, false), Some("0")),
    (Spec::new(GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME, "gam", false, false), Some("USE_PLS_TO_ASSIGN")),
    (Spec::new("floor-blocks", "", true, false), Some("false")),
    (Spec::new(BANDS, "GQB", false, true), None),
    (Spec::new("drop-low-quals", "drop-low-quals", true, false), Some("false")),
    (Spec::new(RGQ, "rgq-threshold", false, false), Some("0.0")),
    (Spec::new(TREE, "", false, false), Some("0.0")),
    (Spec::new("annotations-to-keep", "", false, true), None),
    (Spec::new("format-annotations-to-remove", "", false, true), None),
    (Spec::new("do-qual-score-approximation", "do-qual-approx", true, false), Some("false")),
    (Spec::new("allow-missing-hom-ref-data", "", true, false), Some("false")),
    (Spec::new("keep-all-alts", "", true, false), Some("false")),
    (Spec::new("keep-site-filters", "keep-filters", true, false), Some("false")),
    (Spec::new("add-site-filters-to-genotype", "", true, false), Some("false")),
    (DBSNP, None),
    (VARIANT, None),
    (Spec::new(MODE, "", false, false), None),
];

const OTHER: &[Spec<'static>] = &[
    Spec::new("help", "h", true, true),
    Spec::new("reference", "R", false, false).required().taggable(),
    Spec::new("sequence-dictionary", "", false, false).taggable(),
    Spec::new("max-variants-per-shard", "", false, false),
    Spec::new("input", "I", false, true).taggable(),
    Spec::new("read-index", "read-index", false, true).taggable(),
    Spec::new("read-validation-stringency", "VS", false, false),
    Spec::new("disable-bam-index-caching", "DBIC", true, false),
    Spec::new("annotation", "A", false, true),
    Spec::new("annotations-to-exclude", "AX", false, true),
    Spec::new("annotation-group", "G", false, true),
    Spec::new("disable-tool-default-annotations", "disable-tool-default-annotations", true, false),
    Spec::new("enable-all-annotations", "", true, false),
    Spec::new("founder-id", "founder-id", false, true),
    Spec::new("flow-order-for-annotations", "", false, true),
    Spec::new("assembly-complexity-reference-mode", "", true, false),
    Spec::new("allow-old-rms-mapping-quality-annotation-data", "", true, false),
    Spec::new("dirichlet-prior-pseudo-count", "", false, false),
    Spec::new("dirichlet-keep-prior-in-count", "", true, false),
    Spec::new("pseudo-count-weight-decay-rate", "", false, false),
    Spec::new("denovo-parent-gq-threshold", "", false, false),
    Spec::new("denovo-depth-threshold", "", false, false),
];

fn real(name: &str, value: &str) -> HtsResult<f64> {
    double::parseDouble(&JStr::from(value)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {value}. Failure constructing 'Double' from the string '{value}'."
    )))
}

fn assignment(raw: &str) -> HtsResult<GenotypeAssignmentMethod> {
    GenotypeAssignmentMethod::valueOf(raw).ok_or_else(|| {
        let values = GenotypeAssignmentMethod::VALUES.map(|(_, label)| label).join(", ");
        Failure(1, format!(
            "Argument genotype-assignment-method has a bad value: {raw}. '{raw}' is not a valid value for GenotypeAssignmentMethod. Allowed values are Possible values: {{{values}}} "
        ))
    })
}

struct Selection<'a> {
    names: &'a [String],
    excluded: &'a [String],
    groups: Vec<String>,
    disabled: bool,
    all: bool,
}

impl GATKAnnotationArgumentCollection for Selection<'_> {
    fn getUserEnabledAnnotationNames(&self) -> &[String] { self.names }
    fn getUserDisabledAnnotationNames(&self) -> &[String] { self.excluded }
    fn getUserEnabledAnnotationGroups(&self) -> &[String] { &self.groups }
    fn getDisableToolDefaultAnnotations(&self) -> bool { self.disabled }
    fn getEnableAllAnnotations(&self) -> bool { self.all }
}

struct Arguments {
    settings: Options,
    bands: Vec<i32>,
    mode: Mode,
    shardSize: i32,
    annotations: Vec<InfoFieldAnnotation>,
    genotypes: GenotypeAnnotations,
}

fn parse(args: &ParsedArguments<'_>) -> HtsResult<Arguments> {
    let mut settings = Options::default();
    let mut bands = if args.has(BANDS) { Vec::new() } else { DEFAULT_GQ_BANDS.to_vec() };
    let flag = |key| enabled(args, key, false);
    let mut mode = Mode::Anywhere;
    let genotype = &mut settings.genotypeArgs;
    for (spec, _) in SPECIFIC {
        let key = spec.name;
        let Some(value) = args.get(key) else { continue };
        if value == "null" && !spec.collection && (spec.flag || matches!(key,
            "indel-heterozygosity" | "heterozygosity-stdev" | CALL_CONFIDENCE_LONG_NAME
            | MAX_ALTERNATE_ALLELES_LONG_NAME | MAX_GENOTYPE_COUNT_LONG_NAME
            | SAMPLE_PLOIDY_LONG_NAME | NUM_REF_SAMPLES_LONG_NAME | RGQ | TREE))
        {
            return Err(Failure(1, format!("Illegal argument value: Argument '{key}' is not a nullable argument type.")));
        }
        match key {
            USE_POSTERIORS_TO_CALCULATE_QUAL_LONG_NAME => genotype.usePosteriorProbabilitiesToCalculateQual = flag(key),
            "dont-use-dragstr-priors" => genotype.dontUseDragstrPriors = flag(key),
            "use-new-qual-calculator" => genotype.useNewAFCalculator = flag(key),
            "annotate-with-num-discovered-alleles" => genotype.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED = flag(key),
            "heterozygosity" => genotype.snpHeterozygosity = (value != "null").then(|| real(key, value)).transpose()?,
            "indel-heterozygosity" => genotype.indelHeterozygosity = real(key, value)?,
            "heterozygosity-stdev" => genotype.heterozygosityStandardDeviation = real(key, value)?,
            CALL_CONFIDENCE_LONG_NAME => genotype.standardConfidenceForCalling = real(key, value)?,
            MAX_ALTERNATE_ALLELES_LONG_NAME => genotype.maxAlternateAlleles = integer(key, value)?,
            MAX_GENOTYPE_COUNT_LONG_NAME => genotype.maxGenotypeCount = integer(key, value)?,
            SAMPLE_PLOIDY_LONG_NAME => genotype.samplePloidy = integer(key, value)?,
            NUM_REF_SAMPLES_LONG_NAME => genotype.numRefIfMissing = integer(key, value)?,
            GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME => genotype.genotypeAssignmentMethod = assignment(value)?,
            "floor-blocks" => settings.floorBlocks = flag(key),
            BANDS => {
                for raw in args.values(BANDS) {
                    bands.push(integer(BANDS, raw)?);
                }
            }
            "drop-low-quals" => settings.dropLowQuals = flag(key),
            RGQ => settings.rgqThreshold = real(key, value)?,
            TREE => settings.treeScoreThreshold = real(key, value)?,
            "annotations-to-keep" => settings.annotationsToKeep = args.values(key).to_vec(),
            "format-annotations-to-remove" => settings.formatAnnotationsToRemove = args.values(key).to_vec(),
            "do-qual-score-approximation" => settings.doQualApprox = flag(key),
            "allow-missing-hom-ref-data" => settings.allowMissingHomRefData = flag(key),
            "keep-all-alts" => settings.keepAllAlts = flag(key),
            "keep-site-filters" => settings.keepFilters = flag(key),
            "add-site-filters-to-genotype" => settings.addFiltersToFormatField = flag(key),
            MODE if value != "null" => mode = Mode::from_argument(value)?,
            _ => {}
        }
    }
    if let Some(value) = args.get("read-validation-stringency") {
        if !matches!(value, "STRICT" | "LENIENT" | "SILENT" | "null") {
            return Err(Failure(1, format!(
                "Argument read-validation-stringency has a bad value: {value}. '{value}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} "
            )));
        }
    }
    // The germline resolver already includes StandardAnnotation by default.
    // Only ReblockGVCF also enables the allele-specific group by default.
    let mut selection = Selection {
        names: args.values("annotation"),
        excluded: args.values("annotations-to-exclude"),
        groups: args.values("annotation-group").to_vec(),
        disabled: flag("disable-tool-default-annotations"),
        all: flag("enable-all-annotations"),
    };
    let redundant = selection.groups.iter().any(|g| g == AS_GROUP);
    if !redundant && !selection.disabled {
        selection.groups.push(AS_GROUP.to_owned());
    }
    descriptor::validateJointArguments(args)?;
    let (annotations, genotypes) = makeVariantAnnotations(
        selection.getUserEnabledAnnotationGroups(), selection.getUserEnabledAnnotationNames(),
        selection.getUserDisabledAnnotationNames(), selection.getDisableToolDefaultAnnotations(),
        selection.getEnableAllAnnotations(), |name| {
        Failure(69, format!("Native ReblockGVCF does not support annotation or group {name}"))
    })?;
    if redundant {
        descriptor::warning("GATKAnnotationPluginDescriptor", format_args!(
            "Redundant enabled annotation group ({AS_GROUP}) is enabled for this tool by default"
        ));
    }
    validateFounders(args.values("founder-id"), &annotations, genotypes)?;
    establishFlowOrder(args.values("flow-order-for-annotations"), &annotations, genotypes)?;
    let shardSize = maxVariantsPerShard(args.get("max-variants-per-shard"))?;
    Ok(Arguments { settings, bands, mode, shardSize, annotations, genotypes })
}

pub(super) fn hasValue(args: &ParsedArguments<'_>, key: &str) -> bool {
    args.get(key).is_some_and(|value| value != "null"
        || args.tags(key).first().is_some_and(Option::is_some))
}

// Render tool-specific values before the inherited fields. The shared
// formatter emits the remaining explicit values before all defaults.
pub(super) fn commandLine(args: &ParsedArguments<'_>) -> HtsResult<String> {
    let mut command = String::from("ReblockGVCF");
    let mut defaults = Vec::new();
    let prefix = [
        ("intervals", None, true), ("exclude-intervals", None, true),
        ("interval-set-rule", Some("UNION"), false),
        ("interval-padding", Some("0"), false), ("interval-exclusion-padding", Some("0"), false),
        ("interval-merging-rule", Some("ALL"), false), ("read-validation-stringency", Some("SILENT"), false),
        ("input", None, true), ("read-index", None, true),
        ("reference", None, false), ("sequence-dictionary", None, false),
    ];
    let specific = SPECIFIC.iter().map(|(spec, default)| (spec.name, *default, spec.collection));
    for (key, value, collection) in specific.chain(prefix) {
        if !args.has(key) {
            if key == BANDS {
                defaults.extend([(BANDS, Some("20")), (BANDS, Some("100"))]);
            } else {
                defaults.push((key, value));
            }
            continue;
        }
        // Barclay displays the original operands when a collection comes
        // from an expansion file. Interval arguments bypass this expansion.
        if collection && !matches!(key, "intervals" | "exclude-intervals")
            && crate::queryname_sam::appendOriginalCollection(&mut command, args, key)
        {
            continue;
        }
        for (raw, label) in args.values(key).iter().zip(args.tags(key)) {
            let tag = label.as_deref().map(|text| ParsedArgument::of(key, text))
                .transpose().map_err(|e| Failure(1, e.to_string()))?;
            if raw == "null" && tag.is_none() && !collection {
                command.push(' ');
                continue;
            }
            command.push_str(" --");
            if let Some(tag) = &tag {
                command.push_str(&tag.getDisplayString(key));
            } else {
                command.push_str(key);
            }
            command.push(' ');
            match key {
                "output" | "variant" | "reference" | "sequence-dictionary" | "input" | "read-index" => {
                    command.push_str(raw);
                    if let Some(tag) = &tag {
                        command.push_str(&tag.getDisplayString(""));
                    }
                }
                SUPPORTING_CALLSET_LONG_NAME | DBSNP_LONG_NAME => {
                    if let Some(tag) = &tag {
                        command.push_str(&tag.name);
                        command.push(':');
                    }
                    let path = HtsPath::new(raw).map_err(user)?;
                    command.push_str(path.getURIPath().unwrap_or(raw));
                }
                "heterozygosity" | "indel-heterozygosity" | "heterozygosity-stdev"
                | CALL_CONFIDENCE_LONG_NAME | RGQ | TREE => {
                    command.push_str(&double::toString(real(key, raw)?));
                }
                MAX_ALTERNATE_ALLELES_LONG_NAME | MAX_GENOTYPE_COUNT_LONG_NAME
                | SAMPLE_PLOIDY_LONG_NAME | NUM_REF_SAMPLES_LONG_NAME | BANDS
                | "interval-padding" | "interval-exclusion-padding" => {
                    command.push_str(&integer(key, raw)?.to_string());
                }
                _ => command.push_str(raw),
            }
        }
    }
    defaults.extend([
        ("seconds-between-progress-updates", Some("10.0")),
        ("disable-sequence-dictionary-validation", Some("false")),
        ("create-output-bam-index", Some("true")), ("create-output-bam-md5", Some("false")),
        ("output-cram-version", Some("3.1")), ("create-output-variant-index", Some("true")),
        ("create-output-variant-md5", Some("false")), ("max-variants-per-shard", Some("0")),
        ("lenient", Some("false")), ("add-output-sam-program-record", Some("true")),
        ("add-output-vcf-command-line", Some("true")), ("cloud-prefetch-buffer", Some("40")),
        ("cloud-index-prefetch-buffer", Some("-1")), ("disable-bam-index-caching", Some("false")),
        ("sites-only-vcf-output", Some("false")), ("tmp-dir", None),
    ]);
    let [assembly, rms, prior, keep, decay, parentGq, depth] = descriptor::jointArgumentDefaults(args);
    let plugins = [
        ("annotation", None), ("annotations-to-exclude", None), ("annotation-group", None),
        ("disable-tool-default-annotations", Some("false")), ("enable-all-annotations", Some("false")),
        ("founder-id", None), ("flow-order-for-annotations", None),
        assembly, rms, prior, keep, decay, parentGq, depth,
    ];
    Ok(getCommandLineWithPlugins(&command, args, &defaults, true, &plugins))
}

fn runTool(
    args: &ParsedArguments<'_>,
    bound: Arguments,
    walker: &mut MultiVariantWalker,
    reference: &mut ReferenceContext,
) -> HtsResult<()> {
    let Arguments { settings, bands, mode, shardSize, annotations, genotypes } = bound;
    if mode != Mode::Anywhere && args.values("intervals").is_empty()
        && args.values("exclude-intervals").is_empty()
    {
        return Err(Failure(1, "Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into()));
    }
    let (header, alleleBasedLengthAnnots, engine) = native_header::onTraversalStart(
        args, walker, &settings, &annotations, genotypes,
    )?;
    // GATK allocates the underlying writer before checking the block bands.
    if !hasValue(args, "output") {
        return Err(crate::queryname_sam::exception(
            "java.lang.IllegalArgumentException", "Null object is not allowed here.",
        ));
    }
    let output = args.get("output").ok_or("Missing output")?;
    let mut dictionary = enabled(args, "create-output-variant-index", true)
        .then(|| walker.getBestAvailableSequenceDictionary().clone());
    let mut writer = if shardSize > 0 {
        VariantWalkerBase::createVCFWriterWithShardLimit(args, &mut dictionary, output, shardSize)?
    } else {
        VariantWalkerBase::createVCFWriterWithDictionary(args, &mut dictionary, output)?
    };
    // The filter receives the output block, not the incoming gVCF row.
    // Keep its bounds separate from the walker during mutable traversal.
    let ranges = (mode != Mode::Anywhere).then(|| walker.getTraversalIntervals().to_vec());
    let mut filtered;
    let destination: &mut dyn VariantContextWriter = if let Some(ranges) = &ranges {
        filtered = IntervalFilteringVcfWriter::new(writer.as_mut(), ranges, mode, infoEnabled())?;
        &mut filtered
    } else {
        writer.as_mut()
    };
    run_native(
        walker, reference, destination, header, settings, bands, alleleBasedLengthAnnots,
        annotations, genotypes, engine,
    )
}

fn execute(args: &ParsedArguments<'_>, bound: Arguments) -> HtsResult<()> {
    let master = args.get("sequence-dictionary").filter(|raw| *raw != "null")
        .map(getMasterSequenceDictionary).transpose()?;
    let input = HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
    let referencePath = input.toPath().map_err(user)?;
    let mut reference = ReferenceContext::new(referencePath)?;
    let mut reads = None;
    let mut resources = Vec::new();
    let mut walker = None;
    let result = (|| -> HtsResult<()> {
        // GATKTool opens and validates reads before any features. ReblockGVCF
        // never iterates the ReadsContext, so no read traversal is required.
        if !args.values("input").is_empty() {
            if args.get("read-validation-stringency") == Some("null") {
                return Err(Failure(3, "java.lang.IllegalArgumentException: null validationStringency not allowed".into()));
            }
            reads = Some(ReadsPathDataSource::new(args, Some(referencePath))?);
            crate::read_walker_native::library::initialize_header_arguments(args)?;
        }
        for key in [SUPPORTING_CALLSET_LONG_NAME, DBSNP_LONG_NAME] {
            if hasValue(args, key) {
                let tag = args.tags(key).first().and_then(Option::as_deref).map(featureTagName);
                resources.push(FeatureDataSource::new(args.get(key).ok_or("Missing feature")?, tag)?);
            }
        }
        let driver = walker.insert(MultiVariantWalker::newWithFeatures(
            args, master.as_ref(), reference.getSequenceDictionary()?,
            reads.as_ref().map(|source| (source.getHeader().getSequenceDictionary(), source.has_cram)),
            &resources,
        )?);
        runTool(args, bound, driver, &mut reference)
    })();
    let mut closed = result;
    for resource in &mut resources {
        closed = closed.and(resource.reader.close().map_err(user));
    }
    if let Some(driver) = walker {
        closed = closed.and(driver.close());
    }
    drop(reads);
    closed.and(reference.close())
}

pub(crate) fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut specs: Vec<_> = SPECIFIC.iter().map(|(spec, _)| *spec).collect();
    specs.extend_from_slice(OTHER);
    crate::variant_walker::native::report(run_with_tool_usage(
        args, &specs, Some(crate::main_program::ToolUsage::ReblockGVCF), parse, execute,
    ))
}

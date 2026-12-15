//! Command line declarations in GenotypeGVCFs, its argument collections and VariantLocusWalker.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{
        self as program, Argument, ArgumentExceptionSite as At, Cardinality, ParsedArguments,
    },
    default_gatk_variant_annotation_argument_collection as defaults,
    feature_input::FeatureInput,
    gatk_annotation_plugin_descriptor::{self as descriptor, GATKAnnotationPluginDescriptor},
    gatk_tool::{self, cli::Options},
    genomicsdb_argument_collection::GenomicsDBArgumentCollection,
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_calculation_argument_collection::*,
    genotype_gvcfs::{self, *},
    genotype_gvcfs_annotation_argument_collection::{
        self as annotations, GenotypeGVCFsAnnotationArgumentCollection as AnnotationArgs,
    },
    interval_filtering_vcf_writer::Mode,
    reference_types::{Failure, HtsResult},
    variant_walker::arguments::arg,
};
use jni::JNIEnv;
use std::{ffi::OsStr, process::ExitCode};
const TOOL: &str = "GenotypeGVCFs";
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFs";
const fn field(name: &'static str, short: &'static str, kind: &'static str) -> Argument {
    arg(name, short, kind, Cardinality::Optional)
}
const fn flag(name: &'static str, short: &'static str) -> Argument {
    arg(name, short, "Boolean", Cardinality::Bool)
}
const SPECIFIC: &[(Argument, &str)] = &[
    (flag(ALL_SITES_LONG_NAME, ALL_SITES_SHORT_NAME), "false"),
    (
        flag("merge-input-intervals", "merge-input-intervals"),
        "false",
    ),
    (flag("input-is-somatic", ""), "false"),
    (field("tumor-lod-to-emit", "emit-lod", "Double"), "3.5"),
    (field(SOMATIC_QUALITY_THRESHOLD_NAME, "", "Double"), "3.0"),
    (field("allele-fraction-error", "", "Double"), "0.001"),
    (
        flag(KEEP_COMBINED_LONG_NAME, KEEP_COMBINED_SHORT_NAME),
        "false",
    ),
    (
        flag(USE_POSTERIORS_TO_CALCULATE_QUAL_LONG_NAME, "gp-qual"),
        "false",
    ),
    (flag("dont-use-dragstr-priors", ""), "false"),
    (flag("use-new-qual-calculator", "new-qual"), "true"),
    (flag("annotate-with-num-discovered-alleles", ""), "false"),
    (field("heterozygosity", "", "Double"), "0.001"),
    (field("indel-heterozygosity", "", "Double"), "1.25E-4"),
    (field("heterozygosity-stdev", "", "Double"), "0.01"),
    (
        field(
            CALL_CONFIDENCE_LONG_NAME,
            CALL_CONFIDENCE_SHORT_NAME,
            "Double",
        ),
        "30.0",
    ),
    (field(MAX_ALTERNATE_ALLELES_LONG_NAME, "", "Integer"), "6"),
    (field(MAX_GENOTYPE_COUNT_LONG_NAME, "", "Integer"), "1024"),
    (
        field(SAMPLE_PLOIDY_LONG_NAME, SAMPLE_PLOIDY_SHORT_NAME, "Integer"),
        "2",
    ),
    (
        field(
            SUPPORTING_CALLSET_LONG_NAME,
            SUPPORTING_CALLSET_SHORT_NAME,
            "FeatureInput",
        ),
        "null",
    ),
    (field(NUM_REF_SAMPLES_LONG_NAME, "", "Integer"), "0"),
    (
        field(
            GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME,
            "gam",
            "GenotypeAssignmentMethod",
        ),
        "USE_PLS_TO_ASSIGN",
    ),
    (
        field("genomicsdb-max-alternate-alleles", "", "Integer"),
        "50",
    ),
    (flag("call-genotypes", ""), "false"),
    (flag("genomicsdb-use-bcf-codec", ""), "false"),
    (flag("genomicsdb-shared-posixfs-optimizations", ""), "false"),
    (flag("genomicsdb-use-gcs-hdfs-connector", ""), "false"),
    (
        flag(ONLY_OUTPUT_CALLS_STARTING_IN_INTERVALS_FULL_NAME, ""),
        "false",
    ),
    (
        arg(
            FORCE_OUTPUT_INTERVALS_NAME,
            "",
            "String",
            Cardinality::ManyOptional,
        ),
        "null",
    ),
    (field("dbsnp", "D", "FeatureInput"), "null"),
    (arg("variant", "V", "String", Cardinality::Required), "null"),
    (field("variant-output-filtering", "", "Mode"), "null"),
];

pub struct GenotypeGVCFsArguments<'a> {
    pub genotypeArgs: GenotypeCalculationArgumentCollection<'a>,
    pub genomicsdbArgs: GenomicsDBArgumentCollection,
    pub genotypeGVCFsAnnotationArgs: AnnotationArgs,
    pub plugin: GATKAnnotationPluginDescriptor,
    pub reference: &'a str,
    pub drivingVariantFile: &'a str,
    pub outputFile: &'a str,
    pub dbsnp: Option<(&'a str, Option<&'a str>)>,
    pub includeNonVariants: bool,
    pub mergeInputIntervals: bool,
    pub somaticInput: bool,
    pub tlodThreshold: f64,
    pub sqThreshold: f64,
    pub afTolerance: f64,
    pub keepCombined: bool,
    pub onlyOutputCallsStartingInIntervals: bool,
    pub forceOutputIntervalStrings: &'a [String],
    pub(crate) mode: Mode,
    pub(crate) options: &'a Options,
}
impl GenotypeGVCFsArguments<'_> {
    pub fn getCommandLine(&self) -> &str {
        &self.options.command_line
    }
    pub fn getVariantOutputFiltering(&self) -> &'static str {
        match self.mode {
            Mode::StartsIn => "STARTS_IN",
            Mode::EndsIn => "ENDS_IN",
            Mode::Overlaps => "OVERLAPS",
            Mode::Contained => "CONTAINED",
            Mode::Anywhere => "ANYWHERE",
        }
    }
}

fn assignment(raw: &str) -> HtsResult<GenotypeAssignmentMethod> {
    use GenotypeAssignmentMethod::*;
    match raw {
 "SET_TO_NO_CALL"=>Ok(SET_TO_NO_CALL),
 "USE_PLS_TO_ASSIGN"=>Ok(USE_PLS_TO_ASSIGN),
 "USE_POSTERIORS_ANNOTATION"=>Ok(USE_POSTERIORS_ANNOTATION),
 "SET_TO_NO_CALL_NO_ANNOTATIONS"=>Ok(SET_TO_NO_CALL_NO_ANNOTATIONS),
 "BEST_MATCH_TO_ORIGINAL"=>Ok(BEST_MATCH_TO_ORIGINAL),
 "DO_NOT_ASSIGN_GENOTYPES"=>Ok(DO_NOT_ASSIGN_GENOTYPES),
 "USE_POSTERIOR_PROBABILITIES"=>Ok(USE_POSTERIOR_PROBABILITIES),
 "PREFER_PLS"=>Ok(PREFER_PLS),
 _=>Err(At::InvalidEnum.error(Failure(1,format!("Argument genotype-assignment-method has a bad value: {raw}. '{raw}' is not a valid value for GenotypeAssignmentMethod. Allowed values are Possible values: {{SET_TO_NO_CALL, USE_PLS_TO_ASSIGN, USE_POSTERIORS_ANNOTATION, SET_TO_NO_CALL_NO_ANNOTATIONS, BEST_MATCH_TO_ORIGINAL, DO_NOT_ASSIGN_GENOTYPES, USE_POSTERIOR_PROBABILITIES, PREFER_PLS}} "))))
 }
}

fn execute(
    env: &mut JNIEnv,
    args: &[impl AsRef<OsStr>],
    conditional: &mut bool,
    run: impl FnOnce(&mut JNIEnv, GenotypeGVCFsArguments<'_>) -> HtsResult<()>,
) -> HtsResult<()> {
    let raw = program::platformArguments(env, args)?;
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    crate::logging_utils::initialize(env)?;
    let descriptors = genotype_gvcfs::getPluginDescriptors(&config)?;
    let mut plugin = descriptors.annotationDescriptor;
    let mut fields: Vec<_> = SPECIFIC.iter().map(|(f, _)| *f).collect();
    let common: Vec<_> = gatk_tool::cli::ARGUMENTS
        .iter()
        .copied()
        .filter_map(|mut f| {
            if f.name == "input" {
                f.cardinality = Cardinality::ManyOptional;
            }
            if f.name == "reference" {
                f.cardinality = Cardinality::Required;
            }
            if let Cardinality::ReadFilter(m) = f.cardinality {
                if m.owner.is_some_and(|name| {
                    !descriptors.readFilterDescriptor.discovered.contains(&name)
                }) {
                    return None;
                }
            }
            Some(f)
        })
        .collect();
    fields.extend_from_slice(&common);
    fields.push(annotations::KEEP_SPECIFIC);
    fields.extend(defaults::ARGUMENTS);
    fields.extend(descriptor::ARGUMENTS);
    fields.extend(plugin.dependentArguments());
    let mut display = program::ArgumentDisplay::default();
    let (values, tags) = match program::parseWithDisplay(env, &fields, raw, Some(&mut display))
        .map_err(|e| AnnotationArgs::commandLineFailure(&plugin, e))?
    {
        ParsedArguments::Help => {
            plugin.getAllowedValuesForDescriptorHelp("annotations-to-exclude")?;
            program::print_usage(env, TOOL, "help")?;
            println!("Tool returned:\n0");
            return Ok(());
        }
        ParsedArguments::Version => return crate::main_program::print_version_to_system_out(env),
        ParsedArguments::Values(v, t) => (v, t),
    };
    let mut genotype = GenotypeCalculationArgumentCollection::default();
    let mut db = GenomicsDBArgumentCollection::default();
    let (mut tlod, mut sq, mut af) = (3.5, 3.0, 1e-3);
    let mut mode = Mode::default();
    let mut shared = Vec::new();
    for &(f, ref vals) in &values {
        if common.iter().any(|a| a.name == f.name) {
            shared.push((f, vals.clone()));
            continue;
        }
        program::validateGATKPaths(env, f, vals)?;
        let Some(v) = vals.first() else { continue };
        let flag = v.eq_ignore_ascii_case("true");
        let number = |e: &mut JNIEnv| program::integerValue(e, f, Some(v));
        let real = |e: &mut JNIEnv| descriptor::doubleValue(e, f.name, v);
        match f.name {
            "tumor-lod-to-emit" => tlod = real(env)?,
            SOMATIC_QUALITY_THRESHOLD_NAME => sq = real(env)?,
            "allele-fraction-error" => af = real(env)?,
            USE_POSTERIORS_TO_CALCULATE_QUAL_LONG_NAME => {
                genotype.usePosteriorProbabilitiesToCalculateQual = flag
            }
            "dont-use-dragstr-priors" => genotype.dontUseDragstrPriors = flag,
            "use-new-qual-calculator" => genotype.useNewAFCalculator = flag,
            "annotate-with-num-discovered-alleles" => {
                genotype.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED = flag
            }
            "heterozygosity" => genotype.snpHeterozygosity = Some(real(env)?),
            "indel-heterozygosity" => genotype.indelHeterozygosity = real(env)?,
            "heterozygosity-stdev" => genotype.heterozygosityStandardDeviation = real(env)?,
            CALL_CONFIDENCE_LONG_NAME => genotype.standardConfidenceForCalling = real(env)?,
            MAX_ALTERNATE_ALLELES_LONG_NAME => genotype.maxAlternateAlleles = number(env)?,
            MAX_GENOTYPE_COUNT_LONG_NAME => genotype.maxGenotypeCount = number(env)?,
            SAMPLE_PLOIDY_LONG_NAME => genotype.samplePloidy = number(env)?,
            NUM_REF_SAMPLES_LONG_NAME => genotype.numRefIfMissing = number(env)?,
            GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME => {
                genotype.genotypeAssignmentMethod = assignment(v)?
            }
            "genomicsdb-max-alternate-alleles" => {
                db.maxDiploidAltAllelesThatCanBeGenotyped = number(env)?
            }
            "call-genotypes" => db.callGenotypes = flag,
            "genomicsdb-use-bcf-codec" => db.useBCFCodec = flag,
            "genomicsdb-shared-posixfs-optimizations" => db.sharedPosixFSOptimizations = flag,
            "genomicsdb-use-gcs-hdfs-connector" => db.useGcsHdfsConnector = flag,
            "variant-output-filtering" => {
                mode = Mode::from_argument(v).map_err(|e| At::InvalidEnum.error(e))?
            }
            _ => {}
        }
    }
    let annotationArgs = AnnotationArgs::fromParsed(&values);
    plugin.bindArguments(env, &values)?;
    plugin.validatePluginArgumentValues(&annotationArgs, &values)?;
    let all = |name: &str| {
        values
            .iter()
            .find(|(f, _)| f.name == name)
            .map_or(&[][..], |(_, v)| v.as_slice())
    };
    let one = |name: &str| all(name).first().map(String::as_str);
    let present = |name: &str| values.iter().any(|(f, _)| f.name == name);
    let flag = |name: &str| one(name).is_some_and(|s| s.eq_ignore_ascii_case("true"));
    let tag = |name: &str| {
        tags.get(name)
            .and_then(|v| v.first())
            .and_then(Option::as_deref)
    };
    let feature = |name: &str| one(name).map(|s| (s, tag(name)));
    let support = feature(SUPPORTING_CALLSET_LONG_NAME)
        .map(|(path, label)| FeatureInput::from_argument(path, label));
    genotype.supportVariants = support.as_ref();
    let mut enabled = None;
    let mut options = Options::parse(
        env,
        &fields,
        &config,
        None,
        shared,
        tags.clone(),
        &mut enabled,
    )
    .map_err(|e| {
        if e.1.starts_with("Argument output was missing:") {
            *conditional = false;
            At::Missing.error(e)
        } else {
            e
        }
    })?;
    plugin.resolve(env, &annotationArgs)?;
    *conditional = false;
    let required = |name: &str| {
        one(name).ok_or_else(|| {
            At::Missing.error(Failure(
                1,
                format!("Argument {name} was missing: Argument '{name}' is required"),
            ))
        })
    };
    let outputFile = required("output")?;
    AnnotationArgs::validateMutex(&values)?;
    if present(ONLY_OUTPUT_CALLS_STARTING_IN_INTERVALS_FULL_NAME)
        && present("variant-output-filtering")
    {
        return Err(Failure(1,format!("Argument '{ONLY_OUTPUT_CALLS_STARTING_IN_INTERVALS_FULL_NAME}' cannot be used in conjunction with argument(s) variant-output-filtering")));
    }
    let variant = required("variant")?;
    let reference = required("reference")?;
    if flag(ONLY_OUTPUT_CALLS_STARTING_IN_INTERVALS_FULL_NAME) {
        mode = Mode::StartsIn;
    }
    for name in [SUPPORTING_CALLSET_LONG_NAME, "dbsnp"] {
        if let Some((path, label)) = feature(name) {
            let input = FeatureInput::from_argument(path, label);
            let shown = input.toString(env)?;
            let label = label.map_or_else(|| format!("--{name}"), |tag| format!("--{name}:{tag}"));
            display.0.insert(name, vec![format!("{label} {shown}")]);
        }
    }
    if options.writers.addOutputVCFCommandLine {
        let mut decl = vec![("output", "null")];
        decl.extend(SPECIFIC.iter().map(|(f, v)| (f.name, *v)));
        decl.extend_from_slice(&gatk_tool::DECLARATIONS[1..]);
        decl.push((annotations::KEEP_SPECIFIC.name, "null"));
        decl.extend(
            defaults::ARGUMENTS
                .iter()
                .map(|f| (f.name, if f.kind == "Boolean" { "false" } else { "null" })),
        );
        decl.extend(descriptor::ARGUMENTS.iter().map(|f| (f.name, "null")));
        for (f, owner) in descriptor::DEPENDENT {
            if plugin.isDependentArgumentAllowed(&annotationArgs, owner) {
                let default = match f.name {
                    "dirichlet-prior-pseudo-count" | "pseudo-count-weight-decay-rate" => "1.0",
                    "denovo-parent-gq-threshold" => "20",
                    "denovo-depth-threshold" => "0",
                    _ => "false",
                };
                decl.push((f.name, default));
            }
        }
        options.command_line =
            program::getCommandLine(env, TOOL, &decl, &fields, &config, &values, &display)?;
    }
    options.intervals.use_walker_logger = true;
    let bound = GenotypeGVCFsArguments {
        genotypeArgs: genotype,
        genomicsdbArgs: db,
        genotypeGVCFsAnnotationArgs: annotationArgs,
        plugin,
        reference,
        drivingVariantFile: variant,
        outputFile,
        dbsnp: feature("dbsnp"),
        includeNonVariants: flag(ALL_SITES_LONG_NAME),
        mergeInputIntervals: flag("merge-input-intervals"),
        somaticInput: flag("input-is-somatic"),
        tlodThreshold: tlod,
        sqThreshold: sq,
        afTolerance: af,
        keepCombined: flag(KEEP_COMBINED_LONG_NAME),
        onlyOutputCallsStartingInIntervals: flag(ONLY_OUTPUT_CALLS_STARTING_IN_INTERVALS_FULL_NAME),
        forceOutputIntervalStrings: all(FORCE_OUTPUT_INTERVALS_NAME),
        mode,
        options: &options,
    };
    program::runConfiguredTool(env, OWNER, &config, &options, |env| run(env, bound))
}

pub fn instanceMain(
    env: &mut JNIEnv,
    args: &[impl AsRef<OsStr>],
    run: impl FnOnce(&mut JNIEnv, GenotypeGVCFsArguments<'_>) -> HtsResult<()>,
) -> ExitCode {
    let mut conditional = true;
    match execute(env, args, &mut conditional, run) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => program::report(env, TOOL, e, conditional),
    }
}

use crate::{
    feature_manager::FeatureManager,
    gatk_tool::GATKTool,
    interval_argument_collection::IntervalArgumentCollection,
    reference_data_source::{self, ReferenceDataSource},
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    reference_types::{dictionary, pending, text},
    sequence_dictionary_validation_argument_collection::SequenceDictionaryValidationArgumentCollection,
    simple_interval::SimpleInterval,
    variant_locus_walker::VariantLocusWalker,
};
use jni::objects::JObject;

fn resolveIntervals(
    env: &mut JNIEnv,
    intervals: &IntervalArgumentCollection<Option<String>>,
    dict: &JObject,
    merge: bool,
) -> HtsResult<Option<Vec<SimpleInterval>>> {
    if !intervals.intervalsSpecified() {
        return Ok(None);
    }
    let slices = intervals.getIntervals(env, dict)?;
    let mut locs = Vec::with_capacity(slices.len());
    let mut prev = None;
    let mut name = String::new();
    for loc in slices {
        if prev != Some(loc.index) {
            name = env.with_local_frame(4, |env| -> HtsResult<_> {
                let record = env
                    .call_method(
                        dict,
                        "getSequence",
                        "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                        &[loc.index.into()],
                    )?
                    .l()?;
                text(env, &record, "getSequenceName")
            })?;
            prev = Some(loc.index);
        }
        locs.push(
            SimpleInterval::new(Some(&name), loc.start, loc.stop)
                .map_err(|e| Failure(3, e.to_string()))?,
        );
    }
    transformTraversalIntervals(env, locs, dict, merge).map(Some)
}

impl GenotypeGVCFsArguments<'_> {
    fn traverse(
        &self,
        env: &mut JNIEnv,
        mut walker: VariantLocusWalker,
        reference: &mut dyn ReferenceDataSource,
        features: &mut FeatureManager,
        master: Option<&JObject>,
        reads: Option<(&JObject, bool)>,
    ) -> HtsResult<()> {
        let result = (|| -> HtsResult<()> {
            let opt = self.options;
            let refdict = reference.getSequenceDictionary(env)?;
            let driving = walker.getSequenceDictionaryForDrivingVariants();
            let dict = match driving {
                Some(d) if !crate::index_utils::isSequenceDictionaryFromIndex(env, d)? => d,
                _ => master.unwrap_or(&refdict),
            };
            let intervals = &opt.intervals;
            let resolved = resolveIntervals(env, intervals, dict, self.mergeInputIntervals)?;
            if opt
                .sequence_dictionary_validation_arguments
                .performSequenceDictionaryValidation()
            {
                let read = reads.map(|(d, _)| d);
                GATKTool::validateInputDictionaries(
                    env,
                    master,
                    Some(&refdict),
                    read,
                    reads.is_some_and(|(_, cram)| cram),
                )?;
                for feature in features.getSequenceDictionaries() {
                    for (label, other) in [
                        ("master sequence dictionary", master),
                        ("reference", Some(&refdict)),
                        ("reads", read),
                        ("best available", Some(dict)),
                    ] {
                        if let Some(other) = other {
                            if !env.is_same_object(other, feature)? {
                                gatk_tool::validateDictionaryObjects(
                                    env, label, other, "features", feature, false,
                                )?;
                            }
                        }
                    }
                }
            }
            let mut meter = GATKTool::initializeProgressMeter(
                opt.seconds_between_updates.unwrap_or(10.0),
                "variants",
            )?;
            program::toolInfo(env, OWNER, "Done initializing engine")?;
            if !self.onlyOutputCallsStartingInIntervals
                && self.mode != Mode::Anywhere
                && resolved.is_none()
            {
                return Err(genotype_gvcfs::missingOutputFilteringIntervals());
            }
            if self.somaticInput {
                crate::logging_utils::log(env, OWNER, "warn", concat!(
                    "Note that the Mutect2 reference confidence mode is in BETA -- ",
                    "the likelihoods model and output format are subject to change in subsequent versions.",
                ))?;
            }
            if self.onlyOutputCallsStartingInIntervals {
                crate::logging_utils::log(
                    env,
                    OWNER,
                    "warn",
                    concat!(
                "The --only-output-calls-starting-in-intervals option is deprecated. ",
                "Please use '--variant-output-filtering STARTS_IN' for an equivalent filtering.",
            ),
                )?;
            }
            let args = GermlineArguments {
                genotypeArgs: &self.genotypeArgs,
                plugin: &self.plugin,
                annotationArgs: &self.genotypeGVCFsAnnotationArgs,
                dbSNP: self.dbsnp,
                keepCombined: self.keepCombined,
                forceOutputIntervalStrings: self.forceOutputIntervalStrings,
                includeNonVariants: self.includeNonVariants,
            };
            let path = crate::gatk_path::parse(env, "output", self.outputFile, None)?;
            let path = crate::gatk_path::toPath(env, &path)?;
            let bound = GermlineOutput {
                path: &path,
                dictionary: dict,
                commandLine: &opt.command_line,
                settings: &opt.writers,
                intervals,
                mode: self.mode,
            };
            let mut tool = onTraversalStart(env, &walker, &args, &bound)?;
            if self.somaticInput {
                tool.setSomaticInput(crate::genotype_gvcfs_engine::SomaticThresholds {
                    tlodThreshold: self.tlodThreshold,
                    sqThreshold: self.sqThreshold,
                    afTolerance: self.afTolerance,
                }, self.genotypeArgs.maxAlternateAlleles);
            }
            let traverse = (|| -> HtsResult<()> {
                meter.start(env)?;
                tool.traverse(
                    env,
                    &mut walker,
                    resolved.as_deref(),
                    reference,
                    features,
                    Some(&mut meter),
                )?;
                meter.stop(env)
            })()
            .map_err(|e| pending(env, e));
            tool.finish(env, traverse)
        })()
        .map_err(|e| pending(env, e));
        let shutdown = program::toolInfo(env, OWNER, "Shutting down engine");
        result.and(shutdown).and(walker.onShutdown(env, features))
    }
    fn initializeFeatures(
        &mut self,
        env: &mut JNIEnv,
        reference: &mut dyn ReferenceDataSource,
        master: Option<&JObject>,
        reads: Option<(&JObject, bool)>,
    ) -> HtsResult<()> {
        let mut features = FeatureManager::new(TOOL);
        let mut cache = None;
        let initialized = (|| {
            let settings = *getGenomicsDBOptions(
                &mut cache,
                Some(self.reference),
                &mut self.genomicsdbArgs,
                self.genotypeArgs.maxAlternateAlleles,
                self.genotypeArgs.maxGenotypeCount,
            )?;
            if let Some(side) = self.genotypeArgs.supportVariants {
                features.addToFeatureSources(
                    env,
                    side.getFeaturePath(),
                    side.getTag(),
                    settings,
                )?;
            }
            if let Some((path, tag)) = self.dbsnp {
                features.addToFeatureSources(env, path, tag, settings)?;
            }
            initializeDrivingVariants(
                env,
                &mut features,
                self.drivingVariantFile,
                &mut cache,
                Some(self.reference),
                &mut self.genomicsdbArgs,
                &self.genotypeArgs,
            )
        })();
        let walker = match initialized {
            Ok(w) => w,
            Err(e) => {
                let e = pending(env, e);
                let _ = features.close(env);
                return Err(e);
            }
        };
        self.traverse(env, walker, reference, &mut features, master, reads)
    }
    fn runTool(mut self, env: &mut JNIEnv) -> HtsResult<()> {
        program::toolInfo(env, OWNER, "Initializing engine")?;
        let opt = self.options;
        let master = GATKTool::loadMasterSequenceDictionary(env, opt)?;
        let path = opt
            .referenceArguments
            .getReferencePath(env)?
            .ok_or_else(|| Failure(2, "Missing reference".into()))?;
        let mut reference = reference_data_source::of(env, &path, false)?;
        let result = (|| {
            if opt.inputs.is_empty() {
                return self.initializeFeatures(env, &mut reference, master.as_ref(), None);
            }
            let (source, cram) = GATKTool::initializeReads(env, opt, Some(&path))?;
            let with_reads = (|| {
                let header = source.getHeaderForReads(env)?;
                let dict = dictionary(env, &header)?;
                self.initializeFeatures(env, &mut reference, master.as_ref(), Some((&dict, cram)))
            })()
            .map_err(|e| pending(env, e));
            with_reads.and(source.close(env))
        })()
        .map_err(|e| pending(env, e));
        result.and(reference.close(env))
    }
}
pub fn run_worker_os(env: &mut JNIEnv, args: &[std::ffi::OsString]) -> ExitCode {
    instanceMain(env, args, |env, bound| bound.runTool(env))
}

pub fn run_os(args: &[std::ffi::OsString]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg(TOOL)
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(
            status
                .code()
                .and_then(|c| u8::try_from(c).ok())
                .unwrap_or(1),
        ),
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}

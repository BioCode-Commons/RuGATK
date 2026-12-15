//! Command line declarations in ReblockGVCF and MultiVariantWalker.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{
        self as program, Argument, ArgumentExceptionSite as At, Cardinality, ParsedArguments,
    },
    default_gatk_variant_annotation_argument_collection as defaults,
    feature_input::FeatureInput,
    gatk_annotation_plugin_descriptor::{self as descriptor, GATKAnnotationPluginDescriptor},
    gatk_tool::{self, cli::Options},
    genomicsdb_options::GenomicsDBOptions,
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_calculation_argument_collection::*,
    genotype_gvcfs_annotation_argument_collection::GenotypeGVCFsAnnotationArgumentCollection as AnnotationArgs,
    interval_filtering_vcf_writer::Mode,
    multi_variant_data_source::MultiVariantDataSource,
    reference_types::{Failure, HtsResult},
    variant_walker::arguments::arg,
};
use jni::JNIEnv;
use std::{ffi::OsStr, process::ExitCode};
const TOOL: &str = "ReblockGVCF";
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.variantutils.ReblockGVCF";
const fn field(name: &'static str, short: &'static str, kind: &'static str) -> Argument {
    arg(name, short, kind, Cardinality::Optional)
}
const fn flag(name: &'static str, short: &'static str) -> Argument {
    arg(name, short, "Boolean", Cardinality::Bool)
}
const SPECIFIC: &[(Argument, &str)] = &[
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
    (flag("floor-blocks", ""), "false"),
    (
        arg("gvcf-gq-bands", "GQB", "Integer", Cardinality::ManyOptional),
        "null",
    ),
    (flag("drop-low-quals", "drop-low-quals"), "false"),
    (
        field("rgq-threshold-to-no-call", "rgq-threshold", "Double"),
        "0.0",
    ),
    (
        field("tree-score-threshold-to-no-call", "", "Double"),
        "0.0",
    ),
    (
        arg(
            "annotations-to-keep",
            "",
            "String",
            Cardinality::ManyOptional,
        ),
        "null",
    ),
    (
        arg(
            "format-annotations-to-remove",
            "",
            "String",
            Cardinality::ManyOptional,
        ),
        "null",
    ),
    (
        flag("do-qual-score-approximation", "do-qual-approx"),
        "false",
    ),
    (flag("allow-missing-hom-ref-data", ""), "false"),
    (flag("keep-all-alts", ""), "false"),
    (flag("keep-site-filters", "keep-filters"), "false"),
    (flag("add-site-filters-to-genotype", ""), "false"),
    (field("dbsnp", "D", "FeatureInput"), "null"),
    (
        arg("variant", "V", "GATKPath", Cardinality::ManyRequired),
        "null",
    ),
    (field("variant-output-filtering", "", "Mode"), "null"),
];
struct Arguments<'a> {
    plugin: GATKAnnotationPluginDescriptor,
    reference: &'a str,
    driving: &'a [String],
    outputFile: Option<&'a str>,
    side: [Option<(&'a str, Option<&'a str>)>; 2],
    bands: Vec<i32>,
    settings: super::Options,
    mode: Mode,
    options: &'a Options,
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

fn execute(env: &mut JNIEnv, args: &[impl AsRef<OsStr>], conditional: &mut bool) -> HtsResult<()> {
    let raw = program::platformArguments(env, args)?;
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    crate::logging_utils::initialize(env)?;

    crate::read_walker::filter_options::header::checkPluginConstructors(
        config.read_filter_packages(),
    )?;
    let discovered = config.discoveredReadFilters();
    let mut plugin = GATKAnnotationPluginDescriptor::withPackages(
        super::getDefaultVariantAnnotationGroups(),
        config.get("annotation_packages"),
    );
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
                if m.owner.is_some_and(|name| !discovered.contains(&name)) {
                    return None;
                }
            }
            Some(f)
        })
        .collect();
    fields.extend_from_slice(&common);

    fields.extend(defaults::ARGUMENTS);
    fields.extend(descriptor::ARGUMENTS);
    fields.extend(plugin.dependentArguments());
    let mut display = program::ArgumentDisplay::default();
    let (values, tags) =
        match program::parseWithDisplayAndDiagnostics(env, &fields, raw, &mut display)
            .map_err(|e| AnnotationArgs::commandLineFailure(&plugin, e))?
        {
            ParsedArguments::Help => {
                plugin.getAllowedValuesForDescriptorHelp("annotations-to-exclude")?;
                program::print_usage(env, TOOL, "help")?;
                println!("Tool returned:\n0");
                return Ok(());
            }
            ParsedArguments::Version => {
                return crate::main_program::print_version_to_system_out(env)
            }
            ParsedArguments::Values(v, t) => (v, t),
        };

    let mut bands = super::DEFAULT_GQ_BANDS.to_vec();
    let mut settings = super::Options::default();
    let mut mode = Mode::default();
    let mut shared = Vec::new();
    for &(f, ref vals) in &values {
        if common.iter().any(|a| a.name == f.name) {
            shared.push((f, vals.clone()));
            continue;
        }
        program::validateGATKPaths(env, f, vals)?;
        let Some(v) = vals.first() else { continue };
        let number = |e: &mut JNIEnv| program::integerValue(e, f, Some(v));
        let real = |e: &mut JNIEnv| descriptor::doubleValue(e, f.name, v);
        match f.name {
            "gvcf-gq-bands" => {
                bands = vals
                    .iter()
                    .map(|s| {
                        program::integerValue(env, f, Some(s))
                            .map_err(|e| At::InvalidCollectionNumber.error(e))
                    })
                    .collect::<HtsResult<_>>()?
            }
            "rgq-threshold-to-no-call" => settings.rgqThreshold = real(env)?,
            "tree-score-threshold-to-no-call" => settings.treeScoreThreshold = real(env)?,
            USE_POSTERIORS_TO_CALCULATE_QUAL_LONG_NAME => {
                settings
                    .genotypeArgs
                    .usePosteriorProbabilitiesToCalculateQual = v.eq_ignore_ascii_case("true")
            }
            "dont-use-dragstr-priors" => {
                settings.genotypeArgs.dontUseDragstrPriors = v.eq_ignore_ascii_case("true")
            }
            "use-new-qual-calculator" => {
                settings.genotypeArgs.useNewAFCalculator = v.eq_ignore_ascii_case("true")
            }
            "annotate-with-num-discovered-alleles" => {
                settings.genotypeArgs.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED =
                    v.eq_ignore_ascii_case("true")
            }
            "heterozygosity" => settings.genotypeArgs.snpHeterozygosity = Some(real(env)?),
            "indel-heterozygosity" => settings.genotypeArgs.indelHeterozygosity = real(env)?,
            "heterozygosity-stdev" => {
                settings.genotypeArgs.heterozygosityStandardDeviation = real(env)?
            }
            CALL_CONFIDENCE_LONG_NAME => {
                settings.genotypeArgs.standardConfidenceForCalling = real(env)?
            }
            MAX_ALTERNATE_ALLELES_LONG_NAME => {
                settings.genotypeArgs.maxAlternateAlleles = number(env)?
            }
            MAX_GENOTYPE_COUNT_LONG_NAME => settings.genotypeArgs.maxGenotypeCount = number(env)?,
            SAMPLE_PLOIDY_LONG_NAME => settings.genotypeArgs.samplePloidy = number(env)?,
            NUM_REF_SAMPLES_LONG_NAME => settings.genotypeArgs.numRefIfMissing = number(env)?,
            GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME => {
                settings.genotypeArgs.genotypeAssignmentMethod = assignment(v)?
            }
            "variant-output-filtering" => {
                mode = Mode::from_argument(v).map_err(|e| At::InvalidEnum.error(e))?
            }
            _ => {}
        }
    }
    let annotationArgs =
        defaults::DefaultGATKVariantAnnotationArgumentCollection::fromParsed(&values);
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
    let mut enabled = None;
    // Barclay accepts an explicitly null object; the writer constructor
    // reports it after input and sample checks. A missing argument still fails.
    let mut common_fields = fields.clone();
    if present("output") && one("output").is_none() {
        if let Some(out) = common_fields.iter_mut().find(|f| f.name == "output") {
            out.cardinality = Cardinality::Optional;
        }
    }
    let mut options = Options::parse(
        env,
        &common_fields,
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
            (if name == "variant" {
                At::MissingCollection
            } else {
                At::Missing
            })
            .error(Failure(
                1,
                format!("Argument {name} was missing: Argument '{name}' is required"),
            ))
        })
    };
    let outputFile = one("output");

    required("variant")?;
    let reference = required("reference")?;
    settings.dropLowQuals = flag("drop-low-quals");
    settings.floorBlocks = flag("floor-blocks");
    settings.annotationsToKeep = all("annotations-to-keep").to_vec();
    settings.formatAnnotationsToRemove = all("format-annotations-to-remove").to_vec();
    settings.doQualApprox = flag("do-qual-score-approximation");
    settings.allowMissingHomRefData = flag("allow-missing-hom-ref-data");
    settings.keepAllAlts = flag("keep-all-alts");
    settings.keepFilters = flag("keep-site-filters");
    settings.addFiltersToFormatField = flag("add-site-filters-to-genotype");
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

        let defaults: Vec<_> = super::DEFAULT_GQ_BANDS.iter().map(i32::to_string).collect();
        for (field, value) in SPECIFIC {
            if field.name == "gvcf-gq-bands" && !present(field.name) {
                decl.extend(defaults.iter().map(|d| (field.name, d.as_str())));
            } else {
                decl.push((field.name, *value))
            }
        }
        decl.extend_from_slice(&gatk_tool::DECLARATIONS[1..]);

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

    let bound = Arguments {
        plugin,
        reference,
        driving: all("variant"),
        outputFile,
        side: [feature(SUPPORTING_CALLSET_LONG_NAME), feature("dbsnp")],
        bands,
        settings,
        mode,
        options: &options,
    };
    program::runConfiguredTool(env, OWNER, &config, &options, |env| bound.runTool(env))
}
use crate::{
    feature_manager::FeatureManager,
    gatk_tool::GATKTool,
    reference_data_source::{self, ReferenceDataSource},
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    reference_types::{dictionary, pending},
    sequence_dictionary_validation_argument_collection::SequenceDictionaryValidationArgumentCollection,
};
use jni::objects::JObject;

impl Arguments<'_> {
    fn traverse(
        &mut self,
        env: &mut JNIEnv,
        walker: &MultiVariantDataSource,
        reference: &mut dyn ReferenceDataSource,
        features: &FeatureManager,
        master: Option<&JObject>,
        reads: Option<(&JObject, bool)>,
    ) -> HtsResult<()> {
        let opt = self.options;
        let refdict = reference.getSequenceDictionary(env)?;
        let driving = &walker.dictionary;
        let dict = if !driving.is_null()
            && !crate::index_utils::isSequenceDictionaryFromIndex(env, driving)?
        {
            driving
        } else {
            master.unwrap_or(&refdict)
        };
        let intervals = &opt.intervals;
        let resolved = if intervals.intervalsSpecified() {
            let slices = intervals.getIntervals(env, dict)?;
            Some(crate::interval_utils::convertGenomeLocsToSimpleIntervals(
                env, slices, dict,
            )?)
        } else {
            None
        };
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
        if resolved.is_some() {
            walker.requireIndex()?;
        }
        let mut meter = GATKTool::initializeProgressMeter(
            opt.seconds_between_updates.unwrap_or(10.0),
            "variants",
        )?;
        program::toolInfo(env, OWNER, "Done initializing engine")?;

        if self.mode != Mode::Anywhere && resolved.is_none() {
            return Err(gatk_tool::missingOutputFilteringIntervalsFor(
                crate::multi_variant_walker::STARTUP,
            ));
        }
        let referencePath = opt
            .referenceArguments
            .getReferencePath(env)?
            .ok_or_else(|| Failure(2, "Missing reference".into()))?;
        let mut reader = None;
        let result = (|| -> HtsResult<()> {
            let lines = gatk_tool::getDefaultToolVCFHeaderLines(
                env,
                opt.writers.addOutputVCFCommandLine,
                TOOL,
                &opt.command_line,
            )?;
            let input = super::Inputs {
                inputHeader: &walker.header,
                samples: &walker.samples,
                toolHeaderLines: &lines,
                bands: &self.bands,
                annotations: &self.plugin,
                dbsnp: self.side[1].is_some(),
            };
            let mut tool = super::ReblockGVCF::onTraversalStartWithWriter(
                env,
                input,
                std::mem::take(&mut self.settings),
                |env| {
                    Ok(reader.insert(
                        crate::cached_reference::CachingIndexedFastaSequenceFile::new(
                            env,
                            &referencePath,
                        )?,
                    ))
                },
                |env| {
                    let file = self.outputFile.ok_or_else(nullOutput)?;
                    let path = crate::gatk_path::parse(env, "output", file, None)?;
                    let path = crate::gatk_path::toPath(env, &path)?;
                    gatk_tool::createVCFWriter(
                        env,
                        OWNER,
                        &path,
                        dict,
                        &opt.writers,
                        intervals,
                        self.mode,
                    )
                },
            )?;
            let traversal = (|| -> HtsResult<()> {
                meter.start(env)?;
                walker.traverse(env, resolved.as_deref(), &mut tool, |e, loc| {
                    meter.update(e, |_| {
                        Ok(Some((loc.getContig().to_owned(), loc.getStart())))
                    })?;
                    Ok(())
                })?;
                meter.stop(env)
            })()
            .map_err(|e| pending(env, e));
            traversal.and(tool.closeTool(env))
        })()
        .map_err(|e| pending(env, e));
        result.and(reader.map_or(Ok(()), |r| r.close(env).map_err(Into::into)))
    }
    fn initializeFeatures(
        &mut self,
        env: &mut JNIEnv,
        reference: &mut dyn ReferenceDataSource,
        master: Option<&JObject>,
        reads: Option<(&JObject, bool)>,
    ) -> HtsResult<()> {
        let mut features = FeatureManager::new(TOOL);

        let mut walker = MultiVariantDataSource::new();
        let result = (|| {
            let settings = GenomicsDBOptions {
                reference: Some(self.reference),
                ..Default::default()
            };
            for &(path, tag) in self.side.iter().flatten() {
                features.addFrom(
                    env,
                    path,
                    tag,
                    settings,
                    crate::feature_data_source::ReaderOrigin::MultiFeature,
                )?;
            }
            walker.initializeDrivingVariants(
                env,
                &mut features,
                self.driving,
                settings,
                self.options
                    .sequence_dictionary_validation_arguments
                    .performSequenceDictionaryValidation(),
            )?;
            self.traverse(env, &walker, reference, &features, master, reads)
        })()
        .map_err(|e| pending(env, e));
        let shutdown = program::toolInfo(env, OWNER, "Shutting down engine");
        result
            .and(shutdown)
            .and(features.close(env))
            .and(walker.close(env))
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
    let mut conditional = true;
    match execute(env, args, &mut conditional) {
        Ok(()) => ExitCode::SUCCESS,
        Err(mut e) => {
            if e.0 == 3 {
                truncateTrace(env, &mut e.1)
            } else if let Some(trace) = &mut e.2 {
                truncateTrace(env, trace)
            }
            program::report(env, TOOL, e, conditional)
        }
    }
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

fn nullOutput() -> Failure {
    use crate::java_stack_trace::Site;
    let mut error = crate::utils::nonNull(&JObject::null()).unwrap_err();
    const UTILS: &str = "org.broadinstitute.hellbender.utils.Utils";
    const GATK: &str = "org.broadinstitute.hellbender.engine.GATKTool";
    for site in [
        Site::new(UTILS, "nonNull", "Utils.java", 643),
        Site::new(UTILS, "nonNull", "Utils.java", 631),
        Site::new(GATK, "createVCFWriter", "GATKTool.java", 914),
        Site::new(GATK, "createVCFWriter", "GATKTool.java", 902),
        Site::new(OWNER, "createVcfWriter", "ReblockGVCF.java", 308),
        Site::new(OWNER, "onTraversalStart", "ReblockGVCF.java", 303),
    ]
    .into_iter()
    .chain(gatk_tool::variantWalkerCallers(false))
    {
        error = site.native(error);
    }
    error
}

fn truncateTrace(env: &mut JNIEnv, trace: &mut String) {
    use crate::annotation_trace::vm_option;
    let limit = if vm_option(env, "StackTraceInThrowable").is_ok_and(|s| s == "false") {
        0
    } else {
        match vm_option(env, "MaxJavaStackTraceDepth")
            .ok()
            .and_then(|s| s.parse::<usize>().ok())
        {
            None | Some(0) => return,
            Some(d) => d,
        }
    };
    let mut count = 0;
    let mut truncated = false;
    let lines = trace
        .split('\n')
        .filter(|line| {
            if line.starts_with("Caused by: ") {
                count = 0;
            }
            if line.starts_with("\tat ") {
                count += 1;
                if count > limit {
                    truncated = true;
                    return false;
                }
            }
            !(line.starts_with("\t... ") && truncated)
        })
        .collect::<Vec<_>>();
    if truncated {
        *trace = lines.join("\n");
    }
}

//! HaplotypeCaller command line and GATKTool lifecycle for ordinary assembly.
#![allow(non_snake_case)]
use crate::{
    assembly_region_argument_collection::{self as regions, AssemblyRegionArgumentCollection},
    assembly_region_walker::ShardTraversal,
    command_line_program::{
        self as program, ArgumentExceptionSite as At, Cardinality, ParsedArguments,
    },
    default_gatk_variant_annotation_argument_collection::{
        self as annotation, DefaultGATKVariantAnnotationArgumentCollection,
    },
    feature_input::FeatureInput,
    feature_manager::FeatureManager,
    gatk_annotation_plugin_descriptor::{self as plugins, GATKAnnotationPluginDescriptor},
    gatk_tool::{self, cli::Options, GATKTool},
    genotype_calculation_argument_collection::{
        SUPPORTING_CALLSET_LONG_NAME, SUPPORTING_CALLSET_SHORT_NAME,
    },
    haplotype_caller::{self, HaplotypeCaller, OutputArguments, HC},
    haplotype_caller_argument_collection::{
        self as arguments, HaplotypeCallerArgumentCollection, PLOIDY_REGIONS_NAME,
    },
    haplotype_caller_engine::{makeStandardHCReadFilters, ActivityTraversal},
    java_stack_trace::{CallerScope, Site},
    reference_data_source::ReferenceDataSource,
    reference_file_source::ReferenceFileSource,
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    reference_types::{dictionary, get_sequences, Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{objects::JObject, JNIEnv};
use std::{ffi::OsString, process::ExitCode};
#[path = "header.rs"]
mod header;
const TOOL: &str = "HaplotypeCaller";

struct Command {
    hcArgs: HaplotypeCallerArgumentCollection<'static>,
    assemblyRegionArgs: AssemblyRegionArgumentCollection,
    annotations: GATKAnnotationPluginDescriptor,
    supportVariants: Option<(String, Option<String>)>,
    ploidyRegions: Option<(String, Option<String>)>,
    options: Options,
    config: crate::gatk_config::GATKConfig,
}

fn parse(
    env: &mut JNIEnv,
    args: &[OsString],
    enabled: &mut Option<Vec<String>>,
) -> HtsResult<Option<Command>> {
    let raw = program::platformArguments(env, args)?;
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    crate::logging_utils::initialize(env)?;
    let discovered = config.discoveredReadFilters();
    let defaults = makeStandardHCReadFilters();
    let mut fields = arguments::ARGUMENTS.to_vec();
    fields.push(crate::variant_walker::arguments::arg(
        SUPPORTING_CALLSET_LONG_NAME,
        SUPPORTING_CALLSET_SHORT_NAME,
        "FeatureInput",
        Cardinality::Optional,
    ));
    fields.push(crate::variant_walker::arguments::arg(
        PLOIDY_REGIONS_NAME,
        PLOIDY_REGIONS_NAME,
        "FeatureInput",
        Cardinality::Optional,
    ));
    fields.extend_from_slice(regions::arguments::ARGUMENTS);
    let mut plugin = GATKAnnotationPluginDescriptor::withPackages(
        haplotype_caller::getDefaultVariantAnnotationGroups(),
        config.get("annotation_packages"),
    );
    fields.extend_from_slice(&annotation::ARGUMENTS);
    fields.extend(plugins::ARGUMENTS);
    fields.extend(plugin.dependentArguments());
    fields.extend(
        gatk_tool::cli::ARGUMENTS
            .iter()
            .copied()
            .filter_map(|mut field| {
                if field.name == "reference" {
                    field.cardinality = Cardinality::Required;
                }
                if let Cardinality::ReadFilter(meta) = field.cardinality {
                    if meta.owner.is_some_and(|owner| !discovered.contains(&owner)) {
                        return None;
                    }
                }
                Some(field)
            }),
    );
    let mut display = program::ArgumentDisplay::default();
    let (values, tags) = match program::parseHaplotypeCallerWithDisplayAndDiagnostics(
        env,
        &fields,
        raw,
        &mut display,
    )? {
        ParsedArguments::Help => {
            program::print_usage(env, TOOL, "help")?;
            println!("Tool returned:\n0");
            return Ok(None);
        }
        ParsedArguments::Version => {
            crate::main_program::print_version_to_system_out(env)?;
            return Ok(None);
        }
        ParsedArguments::Values(v, t) => (v, t),
    };
    let mut hcArgs = HaplotypeCallerArgumentCollection::new(env)?;
    let mut assemblyRegionArgs = AssemblyRegionArgumentCollection::default();
    let annotations = DefaultGATKVariantAnnotationArgumentCollection::fromParsed(&values);
    plugin.bindArguments(env, &values)?;
    let mut common = Vec::new();
    let mut supportVariants = None;
    let mut ploidyRegions = None;
    for (field, vs) in &values {
        if matches!(field.name, SUPPORTING_CALLSET_LONG_NAME | PLOIDY_REGIONS_NAME) {
            program::validateGATKPaths(env, field, vs)?;
            let tag = tags
                .get(field.name)
                .and_then(|v| v.first())
                .cloned()
                .flatten();
            let input = vs.first().map(|path| (path.clone(), tag));
            if field.name == PLOIDY_REGIONS_NAME {
                ploidyRegions = input;
            } else {
                supportVariants = input;
            }
            continue;
        }
        if annotation::ARGUMENTS.iter().any(|f| f.name == field.name)
            || plugins::ARGUMENTS.iter().any(|f| f.name == field.name)
            || plugins::DEPENDENT.iter().any(|(f, _)| f.name == field.name)
            || hcArgs.bind(env, field, vs)?
            || assemblyRegionArgs.bind(env, field, vs)?
        {
            continue;
        }
        common.push((*field, vs.clone()));
    }
    let options = Options::parseWithDefaults(
        env,
        &fields,
        &config,
        None,
        common,
        tags,
        enabled,
        defaults.tool_defaults,
    );
    if let Some(names) = enabled.as_mut() {
        // Barclay resolves the annotation descriptor after read filters and
        // before checking the tool's required arguments.
        if let Err(error) = plugin
            .validatePluginArgumentValues(&annotations, &values)
            .and_then(|_| plugin.resolve(env, &annotations))
        {
            *enabled = None;
            return Err(error);
        }
        for (_, owner) in plugins::DEPENDENT {
            if plugin.isDependentArgumentAllowed(&annotations, owner) {
                names.push(owner.to_string());
            }
        }
        // Barclay mutex validation checks presence even for an explicit false.
        let supplied = |name: &str| values.iter().any(|(field, _)| field.name == name);
        if supplied(arguments::DRAGEN_3412_GATK_MODE_LONG_NAME)
            && supplied(arguments::DRAGEN_378_GATK_MODE_LONG_NAME)
        {
            return Err(At::MutuallyExclusive.error(Failure(1,
                "Argument 'dragen-mode' cannot be used in conjunction with argument(s) dragen-378-concordance-mode".into(),
            )));
        }
        for (name, collection) in [("output", false), ("input", true), ("reference", false)] {
            if !values
                .iter()
                .any(|(arg, vs)| arg.name == name && (!collection || !vs.is_empty()))
            {
                let site = if collection {
                    At::MissingCollection
                } else {
                    At::Missing
                };
                return Err(site.error(Failure(
                    1,
                    format!("Argument {name} was missing: Argument '{name}' is required"),
                )));
            }
        }
    }
    let mut options = options?;
    for (key, default) in defaults.numbers {
        options.read_filters.numbers.entry(key).or_insert(default);
    }
    if options.writers.addOutputVCFCommandLine {
        for (name, value) in [
            (SUPPORTING_CALLSET_LONG_NAME, &supportVariants),
            (PLOIDY_REGIONS_NAME, &ploidyRegions),
        ] {
            let Some((path, tag)) = value else { continue };
            let input = FeatureInput::from_argument(path, tag.as_deref());
            let label = if let Some(tag) = tag {
                let argument = crate::gatk_path::parse(env, name, path, Some(tag))?;
                let key = env.new_string(name)?;
                let option = env.call_static_method(
                    "org/broadinstitute/barclay/argparser/TaggedArgumentParser",
                    "getDisplayString",
                    "(Ljava/lang/String;Lorg/broadinstitute/barclay/argparser/TaggedArgument;)Ljava/lang/String;",
                    &[(&key).into(), (&argument).into()],
                )?.l()?;
                crate::reference_types::text(env, &option, "toString")?
            } else {
                name.to_owned()
            };
            display.0.insert(
                name,
                vec![format!("--{label} {}", input.toString(env)?)],
            );
        }
        options.command_line = header::command_line(
            env,
            &fields,
            &values,
            &display,
            &config,
            &annotations,
            &plugin,
        )?;
    }
    haplotype_caller::customCommandLineValidation(env, &mut hcArgs, &mut options, &fields, &values)
        .map_err(|error| {
            const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
            let [_, run, entry, main] = program::commandLineCallerSites();
            error.at_callers(&[
                Site::new(PROGRAM, "parseArgs", "CommandLineProgram.java", 249),
                Site::new(PROGRAM, "instanceMain", "CommandLineProgram.java", 218),
                run, entry, main,
            ])
        })?;
    Ok(Some(Command {
        hcArgs,
        assemblyRegionArgs,
        annotations: plugin,
        supportVariants,
        ploidyRegions,
        options,
        config,
    }))
}

fn intervals(
    env: &mut JNIEnv,
    engine: &GATKTool,
    header: &JObject,
) -> HtsResult<Vec<SimpleInterval>> {
    let convert = |name: &str, start, end| {
        SimpleInterval::new(Some(name), start, end).map_err(|e| Failure(3, format!("{e:?}")))
    };
    if let Some((bounds, _)) = &engine.bounds {
        return bounds
            .iter()
            .map(|(name, start, end)| convert(name, *start, *end))
            .collect();
    }
    let dict = dictionary(env, header)?;
    get_sequences(env, &dict)?
        .into_iter()
        .map(|(name, end)| convert(&name, 1, end))
        .collect()
}

fn callers(line: i32) -> CallerScope {
    let mut sites = program::runToolSites(line);
    sites.reverse();
    CallerScope::enter(&sites)
}

impl Command {
    fn run(self, env: &mut JNIEnv) -> HtsResult<()> {
        let Self {
            hcArgs,
            assemblyRegionArgs,
            annotations,
            supportVariants,
            ploidyRegions,
            options,
            config,
        } = self;
        program::runConfiguredTool(env, HC, &config, &options, |env| {
            program::toolInfo(env, HC, "Initializing engine")?;
            let mut reference = None;
            let mut engine = None;
            let mut features = FeatureManager::new(TOOL);
            let support = supportVariants
                .as_ref()
                .map(|(path, tag)| FeatureInput::from_argument(path, tag.as_deref()));
            let ploidyCodec = std::sync::OnceLock::new();
            let ploidy = ploidyRegions.as_ref().map(|(path, tag)| {
                FeatureInput::from_argument(path, tag.as_deref()).withCodecCache(&ploidyCodec)
            });
            let mut hcArgs: HaplotypeCallerArgumentCollection<'_> = hcArgs;
            hcArgs.standardArgs.genotypeArgs.supportVariants = support.as_ref();
            hcArgs.ploidyRegions = ploidy;
            let result = (|| {
                {
                    let _caller = callers(148);
                    let _startup = CallerScope::enter(&[Site::new(
                        "org.broadinstitute.hellbender.engine.AssemblyRegionWalker",
                        "onStartup",
                        "AssemblyRegionWalker.java",
                        79,
                    )]);
                    engine = Some(GATKTool::onStartupWithReadsAndFeatures(
                        env,
                        &options,
                        Some(&mut reference),
                        support.is_some() || ploidy.is_some(),
                        |env| {
                            if support.is_none() && ploidy.is_none() {
                                return Ok(Vec::new());
                            }
                            let source = options.referenceArguments.getReferenceFileName(env)?;
                            let path = source
                                .as_ref()
                                .map(|v| env.get_string(v).map(String::from))
                                .transpose()?;
                            use crate::feature_data_source::ReaderOrigin;
                            for (input, origin) in [
                                (support, ReaderOrigin::LocusFeature),
                                (ploidy, ReaderOrigin::NamedFeature),
                            ] {
                                if let Some(input) = input {
                                    features.addInput(
                                        env, input, input.getTag(),
                                        crate::genomicsdb_options::GenomicsDBOptions {
                                            reference: path.as_deref(),
                                            ..Default::default()
                                        },
                                        origin,
                                    )?;
                                }
                            }
                            let dict = features
                                .getSequenceDictionaries()
                                .map(|d| env.new_local_ref(d))
                                .collect::<jni::errors::Result<Vec<_>>>()?;
                            Ok(dict)
                        },
                    )?);
                }
                let reads = engine.as_ref().expect("initialized");
                let header = reads.getHeaderForReads(env)?;
                assemblyRegionArgs.validate()?;
                let intervals = intervals(env, reads, &header)?;
                let path = options
                    .referenceArguments
                    .getReferencePath(env)?
                    .ok_or_else(|| Failure(2, "A reference file is required".into()))?;
                let reference = reference
                    .as_mut()
                    .ok_or_else(|| Failure(2, "A reference file is required".into()))?;
                let outputVCF = crate::gatk_path::parse(
                    env,
                    "output",
                    options.output.as_deref().ok_or_else(|| {
                        Failure(
                            1,
                            "Argument output was missing: Argument 'output' is required".into(),
                        )
                    })?,
                    None,
                )?;
                let output = OutputArguments {
                    outputVCF: &outputVCF,
                    createOutputVariantIndex: options.writers.createOutputVariantIndex,
                    createOutputVariantMD5: options.writers.createOutputVariantMD5,
                    outputSitesOnlyVCFs: options.writers.outputSitesOnlyVCFs,
                    addOutputVCFCommandLine: options.writers.addOutputVCFCommandLine,
                    commandLine: &options.command_line,
                };
                let traversal = ShardTraversal {
                    inputs: &options.inputs,
                    indices: &[],
                    intervals: &intervals,
                    assemblyRegionArgs: &assemblyRegionArgs,
                    nonRandomDownsamplingMode: false,
                    samplesToKeep: &[],
                };
                let activity = ActivityTraversal {
                    traversal,
                    minBaseQualityScore: hcArgs.assemblyArgs.minBaseQualityScore,
                    refModelDelQual: hcArgs.assemblyArgs.refModelDelQual,
                    activeRegionAltMultiplier: hcArgs.activeRegionAltMultiplier,
                };
                program::toolInfo(env, HC, "Done initializing engine")?;
                let _caller = callers(150);
                let mut annotationEngine = haplotype_caller::buildResolvedAnnotationEngine(
                    annotations,
                    hcArgs.assemblyArgs.emitReferenceConfidence,
                    hcArgs.assemblyArgs.filterAlleles,
                )?;
                let mut referenceReader = ReferenceFileSource::new(env, &path, false)?;
                let mut doWorkLine = 1124;
                let result = HaplotypeCaller::onTraversalStart(
                    env,
                    reads,
                    &header,
                    reference,
                    Some(&options.read_filters),
                    &mut referenceReader,
                    hcArgs,
                    &activity,
                    &output,
                    &options.writers,
                    &mut annotationEngine,
                    &mut features,
                    &mut doWorkLine,
                )
                .map_err(|e| {
                    let caller = Site::new(
                        "org.broadinstitute.hellbender.engine.GATKTool",
                        "doWork",
                        "GATKTool.java",
                        doWorkLine,
                    );
                    if e.0 == 3 {
                        program::runToolException(env, e.at_runtime(&[caller]), 150)
                    } else if e.2.is_some() {
                        e.at_callers(&[caller]).at_callers(&CallerScope::frames())
                    } else {
                        e
                    }
                });
                result.and(referenceReader.close(env))
            })()
            .map_err(|e| program::commandLineException(env, e));
            let mut result = result.and(program::toolInfo(env, HC, "Shutting down engine"));
            if let Some(source) = reference {
                result = result.and(source.close(env));
            }
            if let Some(reads) = engine {
                result = result.and(reads.close(env));
            }
            result.and(features.close(env))
        })
    }
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[OsString]) -> ExitCode {
    let mut enabled = None;
    let result = parse(env, args, &mut enabled).and_then(|cmd| match cmd {
        Some(cmd) => cmd.run(env),
        None => Ok(()),
    });
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(failure) => match enabled {
            None => program::report(env, TOOL, failure, true),
            Some(names) => program::report_with_usage(env, failure, |env| {
                program::print_enabled_plugin_usage(env, TOOL, &names)
            }),
        },
    }
}

pub fn run_os(args: &[OsString]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg(TOOL)
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(status.code().and_then(|v| v.try_into().ok()).unwrap_or(1)),
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

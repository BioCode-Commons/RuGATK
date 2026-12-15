//! Command-line and engine lifecycle for tools traversing covered loci.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{
        self as program, Argument, ArgumentExceptionSite as At, Cardinality, ParsedArguments,
    },
    gatk_tool::{self, cli::Options, GATKTool},
    java_stack_trace::{CallerScope, Site},
    locus_walker::{LocusWalker, MAX_DEPTH_PER_SAMPLE_NAME},
    mutect2_engine,
    reference_data_source::ReferenceDataSource,
    reference_types::{pending, Failure, HtsResult},
    variant_walker::arguments::arg,
};
use jni::JNIEnv;
use std::ffi::OsString;

pub(crate) trait LocusProgram: Default {
    const TOOL: &'static str;
    const NEEDS_REFERENCE: bool = true;
    const NEEDS_INTERVALS: bool = false;
    const NEEDS_FEATURES: bool = false;
    const MINIMUM_MAPPING_QUALITY: i32 = mutect2_engine::READ_QUALITY_FILTER_THRESHOLD;
    fn getDefaultReadFilters() -> &'static [&'static str] {
        mutect2_engine::makeStandardMutect2ReadFilters()
    }
    fn variants(&self) -> Option<&str> {
        None
    }
    const OWNER: &'static str;
    const ARGUMENTS: &'static [Argument];

    fn bind(&mut self, env: &mut JNIEnv, field: &Argument, values: &[String]) -> HtsResult<()>;
    fn doWork<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        walker: &mut LocusWalker<'_, 'j>,
        variants: Option<&mut crate::feature_data_source::IndexedFeatureSource>,
    ) -> HtsResult<()>;
}

struct Command<T> {
    tool: T,
    variantTag: Option<String>,
    maxDepthPerSample: i32,
    options: Options,
    config: crate::gatk_config::GATKConfig,
}

enum ParseResult<T> {
    Help,
    Version,
    Values(Box<Command<T>>),
}

pub(crate) fn work(line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.engine.GATKTool",
        "doWork",
        "GATKTool.java",
        line,
    )
}
fn callers(line: i32) -> CallerScope {
    let mut sites = program::runToolSites(line);
    sites.reverse();
    CallerScope::enter(&sites)
}

impl<T: LocusProgram> Command<T> {
    fn parse(
        env: &mut JNIEnv,
        args: &[OsString],
        enabled: &mut Option<Vec<String>>,
    ) -> HtsResult<ParseResult<T>> {
        let raw = program::platformArguments(env, args)?;
        let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
        crate::logging_utils::initialize(env)?;
        let discovered = config.discoveredReadFilters();
        let hasReadLengthFilter = T::getDefaultReadFilters().contains(&"ReadLengthReadFilter");
        let mut fields = T::ARGUMENTS.to_vec();
        fields.push(arg(
            MAX_DEPTH_PER_SAMPLE_NAME,
            MAX_DEPTH_PER_SAMPLE_NAME,
            "Integer",
            Cardinality::Optional,
        ));
        fields.extend(
            gatk_tool::cli::ARGUMENTS
                .iter()
                .copied()
                .filter_map(|mut f| {
                    match f.name {
                        "output" => return None,
                        "reference" if T::NEEDS_REFERENCE => f.cardinality = Cardinality::Required,
                        "intervals" if T::NEEDS_INTERVALS => {
                            f.cardinality = Cardinality::ManyRequired
                        }
                        _ => {}
                    }
                    if let Cardinality::ReadFilter(meta) = &mut f.cardinality {
                        if meta.owner.is_some_and(|name| !discovered.contains(&name)) {
                            return None;
                        }
                        // The preconfigured ReadLengthReadFilter has a non-null upper bound.
                        if hasReadLengthFilter && f.name == "max-read-length" {
                            meta.optional = true;
                        }
                    }
                    Some(f)
                }),
        );
        let (values, tags) = match program::parseWithDiagnostics(env, &fields, raw)? {
            ParsedArguments::Help => return Ok(ParseResult::Help),
            ParsedArguments::Version => return Ok(ParseResult::Version),
            ParsedArguments::Values(v, t) => (v, t),
        };
        let mut tool = T::default();
        let mut maxDepthPerSample = 0;
        let mut common = Vec::new();
        for (field, values) in &values {
            if field.name == MAX_DEPTH_PER_SAMPLE_NAME {
                maxDepthPerSample = integer(env, field, values)?;
            } else if field.name != "output"
                && T::ARGUMENTS.iter().any(|arg| arg.name == field.name)
            {
                tool.bind(env, field, values)?;
            } else {
                common.push((*field, values.clone()));
            }
        }
        let variantTag = tags
            .get("variant")
            .and_then(|values| values.first())
            .cloned()
            .flatten();
        let options = Options::parseWithDefaults(
            env,
            &fields,
            &config,
            None,
            common,
            tags,
            enabled,
            T::getDefaultReadFilters(),
        );
        if enabled.is_some() {
            // Barclay resolves read filters before checking required arguments.
            // A required File or reference path may have an explicit null value.
            let required = T::ARGUMENTS
                .iter()
                .filter(|arg| {
                    matches!(arg.name, "output" | "variant")
                        || matches!(arg.cardinality, Cardinality::ManyRequired)
                })
                .map(|arg| {
                    (
                        arg.name,
                        matches!(arg.cardinality, Cardinality::ManyRequired),
                    )
                })
                .chain(T::NEEDS_INTERVALS.then_some(("intervals", true)))
                .chain([("input", true)])
                .chain(T::NEEDS_REFERENCE.then_some(("reference", false)));
            for (name, collection) in required {
                if !values
                    .iter()
                    .any(|(f, v)| f.name == name && (!collection || !v.is_empty()))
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
        let numbers = &mut options.read_filters.numbers;
        numbers
            .entry("minimum-mapping-quality")
            .or_insert(T::MINIMUM_MAPPING_QUALITY.into());
        if hasReadLengthFilter {
            numbers
                .entry("min-read-length")
                .or_insert(mutect2_engine::MIN_READ_LENGTH.into());
        }
        Ok(ParseResult::Values(Box::new(Self {
            tool,
            variantTag,
            maxDepthPerSample,
            options,
            config,
        })))
    }

    fn run(&self, env: &mut JNIEnv) -> HtsResult<()> {
        program::runConfiguredTool(env, T::OWNER, &self.config, &self.options, |env| {
            program::toolInfo(env, T::OWNER, "Initializing engine")?;
            let mut reference = None;
            let mut tool = None;
            let mut features = crate::feature_manager::FeatureManager::new(T::TOOL);
            let tag = self.variantTag.as_deref();
            let variant = self.tool.variants();
            let result = (|| -> HtsResult<()> {
                let mut meter = {
                    let _caller = callers(148);
                    let _startup = CallerScope::enter(&[Site::new(
                        "org.broadinstitute.hellbender.engine.LocusWalker",
                        "onStartup",
                        "LocusWalker.java",
                        128,
                    )]);
                    tool = Some(GATKTool::onStartupWithReadsAndFeatures(
                        env,
                        &self.options,
                        Some(&mut reference),
                        variant.is_some(),
                        |env| {
                            let Some(path) = variant else { return Ok(None); };
                            use crate::reference_input_argument_collection::ReferenceInputArgumentCollection;
                            let source = self.options.referenceArguments.getReferenceFileName(env)?;
                            let reference = source.as_ref().map(|v| env.get_string(v).map(String::from)).transpose()?;
                            features.addFrom(env, path, tag, crate::genomicsdb_options::GenomicsDBOptions {
                                reference: reference.as_deref(),
                                ..Default::default()
                            },crate::feature_data_source::ReaderOrigin::LocusFeature)?;
                            let dictionary = features.getSequenceDictionaries().next().map(|dict| env.new_local_ref(dict)).transpose()?;
                            Ok(dictionary)
                        },
                    )?);
                    if T::NEEDS_FEATURES && variant.is_none() {
                        const ENGINE:&str = "org.broadinstitute.hellbender.engine.GATKTool";
                        let mut sites=vec![
                            Site::new(ENGINE,"checkToolRequirements","GATKTool.java",847),
                            Site::new(ENGINE,"onStartup","GATKTool.java",750),
                        ];
                        sites.extend(CallerScope::frames());
                        return Err(Failure(2,format!("Tool {} requires features, but none were provided",T::TOOL)).with_java_trace(crate::user_exception::CLASS,&sites));
                    }
                    GATKTool::initializeProgressMeter(
                        self.options.seconds_between_updates.unwrap_or(
                            crate::progress_meter::ProgressMeter::DEFAULT_SECONDS_BETWEEN_UPDATES,
                        ),
                        "loci",
                    )?
                };
                let engine = tool.as_ref().expect("initialized");
                if engine.bounds.is_some() {
                    let _caller = callers(148);
                    engine.reads.setTraversalBoundsFrom(
                        env,
                        &self.options.inputs,
                        &[Site::new(
                            "org.broadinstitute.hellbender.engine.LocusWalker",
                            "onStartup",
                            "LocusWalker.java",
                            130,
                        )],
                    )?;
                }
                program::toolInfo(env, T::OWNER, "Done initializing engine")?;
                let _caller = callers(150);
                let mut walker = LocusWalker {
                    owner: T::OWNER,
                    options: &self.options,
                    maxDepthPerSample: self.maxDepthPerSample,
                    engine,
                    reference: reference.as_mut(),
                    meter: &mut meter,
                };
                let source=variant.map(|path| features.lookupDataSource(env,path,tag)).transpose()?;
                self.tool.doWork(env, &mut walker, source)
            })()
            .map_err(|e| pending(env, e));
            let mut result = result.and(program::toolInfo(env, T::OWNER, "Shutting down engine"));
            if let Some(source) = reference {
                result = result.and(source.close(env));
            }
            if let Some(engine) = tool {
                result = result.and(engine.close(env));
            }
            result = result.and(features.close(env));
            result
        })?;
        println!("Tool returned:\nSUCCESS");
        Ok(())
    }
}
pub(crate) fn integer(env: &mut JNIEnv, field: &Argument, values: &[String]) -> HtsResult<i32> {
    program::integerValue(env, field, values.first().map(String::as_str)).map_err(|e| {
        if e.0 == 1 {
            At::InvalidNumber.error(e)
        } else {
            e
        }
    })
}

pub(crate) fn run_worker_os<T: LocusProgram>(
    env: &mut JNIEnv,
    args: &[std::ffi::OsString],
) -> std::process::ExitCode {
    let mut enabled = None;
    let result = Command::<T>::parse(env, args, &mut enabled).and_then(|parsed| match parsed {
        ParseResult::Help => {
            program::print_usage(env, T::TOOL, "help")?;
            println!("Tool returned:\n0");
            Ok(())
        }
        ParseResult::Version => crate::main_program::print_version_to_system_out(env),
        ParseResult::Values(tool) => tool.run(env),
    });
    match result {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(error) => match enabled {
            None => program::report(env, T::TOOL, error, true),
            Some(names) => program::report_with_usage(env, error, |env| {
                program::print_enabled_usage(env, T::TOOL, &names)
            }),
        },
    }
}

pub(crate) fn run_os<T: LocusProgram>(args: &[std::ffi::OsString]) -> std::process::ExitCode {
    use std::process::ExitCode;
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg(T::TOOL)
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

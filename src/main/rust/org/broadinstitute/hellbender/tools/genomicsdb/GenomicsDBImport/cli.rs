//! GenomicsDBImport argument declarations and CommandLineProgram lifecycle.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{
        self as program, Argument, ArgumentExceptionSite, Cardinality, ParsedArguments,
    },
    gatk_tool::{self, cli::Options},
    genomicsdb_import::GenomicsDBImport,
    reference_types::{exception_if, Failure, HtsResult},
    variant_walker::arguments::arg,
};
use jni::JNIEnv;
use std::{ffi::OsString, process::ExitCode};
const TOOL: &str = "GenomicsDBImport";
const OWNER: &str = "org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBImport";
const WORKSPACE: &str = "genomicsdb-workspace-path";
const UPDATE: &str = "genomicsdb-update-workspace-path";
const EXPORT: &str = "output-interval-list-to-file";
const MAP: &str = "sample-name-map";
const SEGMENT: &str = "genomicsdb-segment-size";
const BUFFER: &str = "genomicsdb-vcf-buffer-size";
const MAX_INTERVALS: &str = "max-num-intervals-to-import-in-parallel";
const PARTITIONS: &str = "merge-contigs-into-num-partitions";
const SHARED: &str = "genomicsdb-shared-posixfs-optimizations";
const GCS: &str = "genomicsdb-use-gcs-hdfs-connector";
const OVERWRITE: &str = "overwrite-existing-genomicsdb-workspace";

const fn field(name: &'static str, kind: &'static str) -> Argument {
    arg(name, "", kind, Cardinality::Optional)
}
// Barclay renders the explicit options and non-null defaults in declaration order.
const SPECIFIC: &[(Argument, &str)] = &[
    (field(WORKSPACE, "String"), "null"),
    (field(UPDATE, "String"), "null"),
    (field(SEGMENT, "Long"), "1048576"),
    (
        arg("variant", "V", "String", Cardinality::ManyOptional),
        "null",
    ),
    (field(BUFFER, "Long"), "16384"),
    (field(OVERWRITE, "Boolean"), "false"),
    (field("batch-size", "Integer"), "0"),
    (field("consolidate", "Boolean"), "false"),
    (field(MAP, "String"), "null"),
    (field("validate-sample-name-map", "Boolean"), "false"),
    (field("merge-input-intervals", "Boolean"), "false"),
    (field(EXPORT, "String"), "null"),
    (field("reader-threads", "Integer"), "1"),
    (field(MAX_INTERVALS, "Integer"), "1"),
    (
        arg(PARTITIONS, PARTITIONS, "Integer", Cardinality::Optional),
        "0",
    ),
    (field(SHARED, "Boolean"), "false"),
    (field("header", "FeatureInput"), "null"),
    (field("bypass-feature-reader", "Boolean"), "false"),
    (field("avoid-nio", "Boolean"), "false"),
    (field(GCS, "Boolean"), "false"),
];

fn validate_mutex(values: &[(&Argument, Vec<String>)]) -> HtsResult<()> {
    let set = |name: &str| values.iter().any(|(f, _)| f.name == name);
    for (name, others, required) in [
        (WORKSPACE, [UPDATE, EXPORT], true),
        (UPDATE, [WORKSPACE, "header"], true),
        ("variant", [MAP, "avoid-nio"], false),
    ] {
        let present: Vec<_> = others.iter().copied().filter(|v| set(v)).collect();
        if set(name) {
            if !present.is_empty() {
                return Err(Failure(
                    1,
                    format!(
                        "Argument '{name}' cannot be used in conjunction with argument(s) {}",
                        present.join(" ")
                    ),
                ));
            }
        } else if required && present.is_empty() {
            return Err(ArgumentExceptionSite::Missing.error(Failure(1,format!(
                "Argument {name} was missing: Argument '{name}' is required unless one of {{[{}]}} are provided",others.join(", ")))));
        }
    }
    Ok(())
}

fn long(env: &mut JNIEnv, name: &str, value: &str) -> HtsResult<i64> {
    let raw = env.new_string(value)?;
    match env.call_static_method(
        "java/lang/Long",
        "parseLong",
        "(Ljava/lang/String;)J",
        &[(&raw).into()],
    ) {
        Ok(n) => Ok(n.j()?),
        Err(err) => {
            if exception_if(env, "java/lang/NumberFormatException")?.is_some() {
                Err(ArgumentExceptionSite::InvalidNumber.error(Failure(1,format!("Argument {name} has a bad value: {value}. Failure constructing 'Long' from the string '{value}'."))))
            } else {
                Err(err.into())
            }
        }
    }
}

fn null_workspace(env: &mut JNIEnv) -> Failure {
    use crate::java_stack_trace::Site;
    const UTILS: &str = "org.broadinstitute.hellbender.utils.Utils";
    let mut sites = vec![
        Site::new(UTILS, "nonNull", "Utils.java", 643),
        Site::new(UTILS, "nonNull", "Utils.java", 631),
        Site::new(
            "org.broadinstitute.hellbender.tools.genomicsdb.GATKGenomicsDBUtils",
            "genomicsDBGetAbsolutePath",
            "GATKGenomicsDBUtils.java",
            317,
        ),
        Site::new(
            OWNER,
            "overwriteCreateOrCheckWorkspace",
            "GenomicsDBImport.java",
            1039,
        ),
        Site::new(OWNER, "onTraversalStart", "GenomicsDBImport.java", 680),
    ];
    sites.extend(gatk_tool::variantWalkerCallers(false));
    crate::java_stack_trace::diagnostic(
        env,
        Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        ),
        &sites,
    )
}

fn execute(env: &mut JNIEnv, args: &[OsString], conditional: &mut bool) -> HtsResult<()> {
    let raw = program::platformArguments(env, args)?;
    let mut config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    if raw
        .iter()
        .any(|s| matches!(s.as_str(), "--version" | "-version"))
    {
        return crate::main_program::print_version_to_system_out(env);
    }
    crate::logging_utils::initialize(env)?;
    crate::read_walker::filter_options::header::checkPluginConstructors(
        config.read_filter_packages(),
    )?;
    // Both GenomicsDBImport.getDefaultCloud*BufferSize methods return zero.
    config.values.insert("cloudPrefetchBuffer", "0".into());
    config.values.insert("cloudIndexPrefetchBuffer", "0".into());
    let discovered = config.discoveredReadFilters();
    let mut fields: Vec<_> = SPECIFIC.iter().map(|(f, _)| *f).collect();
    fields.extend(
        gatk_tool::cli::ARGUMENTS
            .iter()
            .copied()
            .filter_map(|mut f| {
                if f.name == "output" {
                    return None;
                }
                if f.name == "input" {
                    f.cardinality = Cardinality::ManyOptional;
                }
                if let Cardinality::ReadFilter(m) = f.cardinality {
                    if m.owner.is_some_and(|owner| !discovered.contains(&owner)) {
                        return None;
                    }
                }
                Some(f)
            }),
    );
    let mut display = program::ArgumentDisplay::default();
    let (mut values, tags) = match program::parseWithDisplay(env, &fields, raw, Some(&mut display))?
    {
        ParsedArguments::Help => {
            program::print_usage(env, TOOL, "help")?;
            println!("Tool returned:\n0");
            return Ok(());
        }
        ParsedArguments::Version => return crate::main_program::print_version_to_system_out(env),
        ParsedArguments::Values(v, t) => (v, t),
    };
    let mut tool = GenomicsDBImport::default();
    for (f, vs) in &mut values {
        if !SPECIFIC.iter().any(|(s, _)| s.name == f.name) {
            continue;
        }
        let Some(value) = vs.first_mut() else {
            continue;
        };
        let name = f.name;
        let flag = value.eq_ignore_ascii_case("true");
        let range = |min: &str| {
            ArgumentExceptionSite::OutOfRange.error(Failure(
                1,
                format!("Argument {name} has a bad value: {value}. minimum allowed value {min}"),
            ))
        };
        match name {
            BUFFER | SEGMENT => {
                let n = long(env, name, value)?;
                if name == BUFFER {
                    if n < 1024 {
                        return Err(range("1024.0"));
                    }
                    tool.vcfBufferSizePerSample = n;
                } else {
                    tool.segmentSize = n;
                }
                *value = n.to_string();
            }
            "reader-threads" | MAX_INTERVALS | PARTITIONS | "batch-size" => {
                let n = program::integerValue(env, f, Some(value))?;
                match name {
                    "batch-size" => tool.batchSize = n,
                    PARTITIONS => {
                        if n < 0 {
                            return Err(range("0"));
                        }
                        tool.mergeContigsIntoNumPartitions = n;
                    }
                    _ if n < 1 => return Err(range("1")),
                    MAX_INTERVALS => tool.maxNumIntervalsToImportInParallel = n,
                    _ => tool.vcfInitializerThreads = n,
                }
            }
            "header" => program::validateGATKPaths(env, f, vs)?,
            OVERWRITE => tool.overwriteExistingWorkspace = flag,
            "consolidate" => tool.doConsolidation = flag,
            "validate-sample-name-map" => tool.validateSampleToReaderMap = flag,
            "merge-input-intervals" => tool.mergeInputIntervals = flag,
            SHARED => tool.sharedPosixFSOptimizations = flag,
            "bypass-feature-reader" => tool.bypassFeatureReader = flag,
            "avoid-nio" => tool.avoidNio = flag,
            GCS => tool.useGcsHdfsConnector = flag,
            _ => {}
        }
    }
    let header_tag = tags
        .get("header")
        .and_then(|t| t.first())
        .cloned()
        .flatten();
    let common = values
        .iter()
        .filter(|(f, _)| !SPECIFIC.iter().any(|(s, _)| s.name == f.name))
        .cloned()
        .collect();
    let mut enabled = None;
    let mut options = Options::parse(env, &fields, &config, None, common, tags, &mut enabled)?;
    *conditional = false;
    validate_mutex(&values)?;
    let all = |k: &str| {
        values
            .iter()
            .find(|(f, _)| f.name == k)
            .map_or(&[][..], |(_, vs)| vs.as_slice())
    };
    let one = |k: &str| all(k).first().map(String::as_str);
    let header = one("header")
        .map(|path| -> HtsResult<_> {
            let tag = header_tag.as_deref();
            let input = crate::feature_input::FeatureInput::from_argument(path, tag);
            let name = input.toString(env)?;
            let label = tag.map_or_else(|| "--header".to_owned(), |tag| format!("--header:{tag}"));
            display.0.insert("header", vec![format!("{label} {name}")]);
            let path = crate::gatk_path::parse(env, "header", input.getFeaturePath(), tag)?;
            crate::gatk_path::toPath(env, &path)
        })
        .transpose()?;
    let mut feature = header.as_ref().zip(one("header")).map(|(path, raw)| {
        crate::feature_data_source::HeaderFeature::new(
            crate::feature_input::FeatureInput::from_argument(raw, header_tag.as_deref()), path,
        )
    });
    tool.workspace = one(WORKSPACE).unwrap_or_default();
    tool.incrementalImportWorkspace = one(UPDATE);
    tool.variantPaths = all("variant");
    tool.sampleNameMapFile = one(MAP);
    tool.intervalListOutputPathString = one(EXPORT);
    tool.headerOverride = header.as_ref();
    tool.cloudPrefetchBuffer = options.cloud_data.unwrap_or(0);
    tool.cloudIndexPrefetchBuffer = options.cloud_index.unwrap_or(0);
    tool.addOutputVCFCommandLine = options.writers.addOutputVCFCommandLine;
    let command;
    if tool.addOutputVCFCommandLine {
        let mut declarations: Vec<_> = SPECIFIC.iter().map(|(f, v)| (f.name, *v)).collect();
        declarations.extend_from_slice(gatk_tool::DECLARATIONS);
        command = program::getCommandLine(
            env,
            TOOL,
            &declarations,
            &fields,
            &config,
            &values,
            &display,
        )?;
        tool.command = &command;
    }
    // The import tool and GATKTool have separate package-private
    // initializeIntervals methods. Both consult the same cached arguments
    // against the dictionary from the merged header, including during updates.
    let intervals = std::mem::take(&mut options.intervals);
    let mut success = false;
    program::runConfiguredTool(env, OWNER, &config, &options, |env| {
        program::toolInfo(env, OWNER, "Initializing engine")?;
        let result = tool
            .run_with_engine(env, &intervals, true, |env, dictionary| {
                use crate::java_stack_trace::{AtJavaSite, CallerScope, Site};
                let startup = Site::new(OWNER, "onStartup", "GenomicsDBImport.java", 481);
                let _startup = CallerScope::enter(&[startup]);
                // Only --header is a FeatureInput. A -V or sample-name-map
                // alone supplies an interval dictionary, not a feature source.
                let engine = gatk_tool::GATKTool::onStartupWithOptionalReadsAndHeader(
                    env,
                    &options,
                    &options.referenceArguments,
                    feature.as_mut(),
                )
                .at_pending(env, startup)?;
                let checked = (|| {
                    if intervals.intervalsSpecified() {
                        intervals.getIntervals(env, dictionary)?;
                    }
                    program::toolInfo(env, OWNER, "Done initializing engine")?;
                    // An explicit Barclay null or an empty update path does not
                    // identify a workspace. Never turn it into the process cwd.
                    if tool.workspace.is_empty()
                        && tool.incrementalImportWorkspace.is_none_or(str::is_empty)
                    {
                        return Err(null_workspace(env));
                    }
                    Ok(())
                })();
                if let Err(error) = checked {
                    if let Some(engine) = engine {
                        let _ = engine.close(env);
                    }
                    return Err(error);
                }
                Ok(engine)
            });
        let shutdown = program::toolInfo(env, OWNER, "Shutting down engine");
        let closed = feature.as_mut().map(|source| source.close(env)).transpose();
        success = result?;
        closed?;
        shutdown
    })?;
    println!("Tool returned:\n{success}");
    Ok(())
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[OsString]) -> ExitCode {
    ExitCode::from(run_worker_status(env, args))
}

pub fn run_worker_status(env: &mut JNIEnv, args: &[OsString]) -> u8 {
    let mut conditional = true;
    match execute(env, args, &mut conditional) {
        Ok(()) => 0,
        Err(failure) => {
            let status = failure.0;
            let _ = program::report(env, TOOL, failure, conditional);
            status
        }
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
        Ok(status) => ExitCode::from(
            status
                .code()
                .and_then(|code| code.try_into().ok())
                .unwrap_or(1),
        ),
        Err(err) => {
            eprintln!("{err}");
            ExitCode::FAILURE
        }
    }
}

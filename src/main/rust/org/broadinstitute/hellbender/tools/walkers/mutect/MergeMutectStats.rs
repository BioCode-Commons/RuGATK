//! Merge statistics from scattered Mutect2 calls.
#![allow(non_snake_case)]
use crate::mutect_stats::MutectStats;
use crate::{
    command_line_program::{self as program, Argument, Cardinality},
    java_stack_trace::Site,
    reference_types::{exception_if, text, Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};
use std::process::ExitCode;
const TOOL: &str = "MergeMutectStats";
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.mutect.MergeMutectStats";
const FIELDS: &[Argument] = &[
    Argument {
        name: "stats",
        short: "",
        kind: "File",
        cardinality: Cardinality::ReadFilter(program::ReadFilterField {
            owner: None,
            member: "stats",
            default_value: "[]",
            collection: true,
            primitive: false,
            optional: false,
            expand: true,
            advanced: false,
            mutex: &[],
            allowed: &[],
        }),
        doc: "Stats from Mutect2 scatters of a single tumor or tumor-normal pair",
    },
    Argument {
        name: "output",
        short: "O",
        kind: "File",
        cardinality: Cardinality::Required,
        doc: "Output stats",
    },
    program::GATK_CONFIG_FILE,
    program::VERBOSITY,
    program::NIO_PROJECT_FOR_REQUESTER_PAYS,
    program::NIO_MAX_REOPENS,
    program::QUIET,
    program::tmpDir,
    program::useJdkDeflater,
    program::useJdkInflater,
];
struct Options {
    input: Vec<String>,
    output: Option<String>,
    quiet: bool,
    tmp_dir: Option<String>,
    retries: i32,
    payer: Option<String>,
    verbosity: Option<String>,
    jdk_deflater: bool,
    jdk_inflater: bool,
}
impl Options {
    fn parse(
        env: &mut JNIEnv,
        config: &crate::gatk_config::GATKConfig,
        values: Vec<(&Argument, Vec<String>)>,
    ) -> HtsResult<Self> {
        let mut options = Self {
            input: Vec::new(),
            output: None,
            quiet: false,
            tmp_dir: None,
            retries: config.gcsMaxRetries(),
            payer: Some(config.gcsProjectForRequesterPays().to_owned()),
            verbosity: Some("INFO".into()),
            jdk_deflater: false,
            jdk_inflater: false,
        };

        for (field, values) in values {
            program::validateGATKPaths(env, field, &values)?;
            if field.name == "stats" {
                options.input = values;
                continue;
            }
            let val = values.into_iter().next();
            let flag = val.as_ref().is_some_and(|v| v.eq_ignore_ascii_case("true"));
            match field.name {
                "output" => options.output = val,
                "QUIET" => options.quiet = flag,
                "tmp-dir" => options.tmp_dir = val,
                "use-jdk-inflater" => options.jdk_inflater = flag,
                "use-jdk-deflater" => options.jdk_deflater = flag,
                "verbosity" => {
                    options.verbosity = program::verbosityValue(env, field, val.as_deref())?
                }
                "gcs-max-retries" => {
                    options.retries = program::integerValue(env, field, val.as_deref())?
                }
                "gcs-project-for-requester-pays" => options.payer = val,
                _ => {}
            }
        }
        for (name, missing) in [
            ("stats", options.input.is_empty()),
            ("output", options.output.is_none()),
        ] {
            if missing {
                let position = if name == "stats" {
                    program::ArgumentExceptionSite::MissingCollection
                } else {
                    program::ArgumentExceptionSite::Missing
                };
                return Err(position.error(Failure(
                    1,
                    format!("Argument {name} was missing: Argument '{name}' is required"),
                )));
            }
        }
        Ok(options)
    }
}

fn system_line(env: &mut JNIEnv, field: &str, msg: &str) -> HtsResult<()> {
    let stream = env
        .get_static_field("java/lang/System", field, "Ljava/io/PrintStream;")?
        .l()?;
    let line = env.new_string(msg)?;
    env.call_method(
        stream,
        "println",
        "(Ljava/lang/String;)V",
        &[(&line).into()],
    )?;
    Ok(())
}
fn instanceMain(env: &mut JNIEnv, raw: Vec<String>, embedded: bool) -> HtsResult<()> {
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    let visible = !embedded || crate::main_program::discoverProgramPackage(env)?;
    if raw
        .iter()
        .any(|v| matches!(v.as_str(), "-version" | "--version"))
    {
        return system_line(env,"out","The Genome Analysis Toolkit (GATK) v4.7.0.0\nHTSJDK Version: 5.0.0\nPicard Version: 3.5.0");
    }
    if !visible {
        return crate::main_program::unknownCommandInEmptyPackage(env, TOOL);
    }
    crate::logging_utils::initialize(env)?;
    let options = match program::parseDecodedArgs(env, FIELDS, raw) {
        Ok(program::ParsedArguments::Help) => {
            program::print_usage(env, TOOL, "help")?;
            return system_line(env, "out", "Tool returned:\n0");
        }
        Ok(program::ParsedArguments::Version) => {
            system_line(env, "err", "Version:4.7.0.0")?;
            return system_line(env, "out", "Tool returned:\n0");
        }
        Ok(program::ParsedArguments::Values(values, _)) => Options::parse(env, &config, values),
        Err(e) => Err(e),
    };
    let options = match options {
        Err(e) if e.0 == 1 => {
            program::print_usage(env, TOOL, "usage")?;
            return Err(e);
        }
        other => other?,
    };
    let start = program::now(env)?;
    let level = options.verbosity.as_deref().unwrap_or("");
    crate::logging_utils::setLoggingLevel(env, level)?;
    program::instanceMainPostParseArgs(
        env,
        OWNER,
        options.tmp_dir.as_deref(),
        options.jdk_deflater,
        options.jdk_inflater,
    )?;
    crate::bucket_utils::setGlobalNIODefaultOptions(
        env,
        options.retries,
        options.payer.as_deref(),
    )?;
    if !options.quiet {
        if let Err(e) = program::printStartupMessage(
            env,
            OWNER,
            &start,
            options.retries,
            options.payer.as_deref(),
            level,
            &config,
        ) {
            if exception_if(env, "java/lang/Exception")?.is_none() {
                return Err(e);
            }
        }
    }
    program::toolInfo(env, OWNER, "Initializing engine")?;
    program::toolInfo(env, OWNER, "Done initializing engine")?;
    let result = doWork(env, &options).map_err(|mut error| {
        if let Some(trace) = error.2.as_mut() {
            *trace = program::runToolException(env, Failure(3, std::mem::take(trace)), 150).1;
        } else if error.0 == 3 {
            return program::runToolException(env, error, 150);
        }
        error
    });
    program::toolInfo(env, OWNER, "Shutting down engine")?;
    let done = if options.quiet {
        Ok(())
    } else {
        program::printCompletion(env, OWNER, &start)
    };
    let message = result?;
    done?;
    system_line(env, "out", &format!("Tool returned:\n{message}"))
}
pub fn run_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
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
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[std::ffi::OsString]) -> ExitCode {
    program::run_command_in_jvm(env, args, false, instanceMain).unwrap_or_else(
        |crate::reference_types::DetailedFailure(code, msg, _)| {
            eprintln!("{msg}");
            ExitCode::from(code)
        },
    )
}

fn file<'j>(env: &mut JNIEnv<'j>, name: &str) -> HtsResult<JObject<'j>> {
    let value = env.new_string(name)?;
    Ok(env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&value).into()])?)
}

fn doWork(env: &mut JNIEnv, options: &Options) -> HtsResult<&'static str> {
    let stats = env.new_object("java/util/LinkedHashSet", "(I)V", &[0.into()])?;
    for path in &options.input {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let input = file(env, path)?;
            env.call_method(&stats, "add", "(Ljava/lang/Object;)Z", &[(&input).into()])?;
            Ok(())
        })?;
    }
    // Keep the original JDK HashMap's key iteration order, including the first unknown statistic on error.
    let scatteredStats = env.new_object("java/util/HashMap", "()V", &[])?;
    let mut values = std::collections::HashMap::<String, Vec<f64>>::new();
    let input = env
        .call_method(&stats, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    while env.call_method(&input, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let input = env
                .call_method(&input, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            for record in MutectStats::readFromFile(env, &input).map_err(scatteredReadFailure)? {
                let name = record
                    .getStatistic()
                    .expect("TableReader returns a column string");
                let values = match values.entry(name.to_owned()) {
                    std::collections::hash_map::Entry::Occupied(entry) => entry.into_mut(),
                    std::collections::hash_map::Entry::Vacant(entry) => {
                        env.with_local_frame(8, |env| -> HtsResult<()> {
                            let key = env.new_string(name)?;
                            env.call_method(
                                &scatteredStats,
                                "put",
                                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                                &[(&key).into(), (&key).into()],
                            )?;
                            Ok(())
                        })?;
                        entry.insert(Vec::new())
                    }
                };
                values.push(record.getValue());
            }
            Ok(())
        })?;
    }
    let keys = env
        .call_method(&scatteredStats, "keySet", "()Ljava/util/Set;", &[])?
        .l()?;
    let it = env
        .call_method(keys, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    let mut aggregated = Vec::new();
    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        aggregated.push(env.with_local_frame(12, |env| -> HtsResult<MutectStats> {
            let key = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            let name = text(env, &key, "toString")?;
            if name != "callable" {
                return Err(unsupportedStatistic(&name));
            }
            let fields = &values[&name];
            let array = env.new_double_array(fields.len() as i32)?;
            env.set_double_array_region(&array, 0, fields)?;
            let stream = env
                .call_static_method(
                    "java/util/Arrays",
                    "stream",
                    "([D)Ljava/util/stream/DoubleStream;",
                    &[(&array).into()],
                )?
                .l()?;
            let sum = env.call_method(stream, "sum", "()D", &[])?.d()?;
            Ok(MutectStats::new(Some(name), sum))
        })?);
    }
    let output = file(env, options.output.as_deref().expect("required output"))?;
    MutectStats::writeToFile(env, &aggregated, &output)
        .map_err(|e| crate::mutect_stats::at(e, &[site("doWork", 55)]))?;
    Ok("SUCCESS")
}

fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "MergeMutectStats.java", line)
}

fn scatteredReadFailure(error: Failure) -> Failure {
    crate::mutect_stats::at(
        error,
        &[
            site("lambda$doWork$2", 36),
            Site::java_base(
                "java.util.stream.ReferencePipeline$7$1",
                "accept",
                "ReferencePipeline.java",
                273,
            ),
            Site::java_base(
                "java.util.Iterator",
                "forEachRemaining",
                "Iterator.java",
                133,
            ),
            Site::java_base(
                "java.util.Spliterators$IteratorSpliterator",
                "forEachRemaining",
                "Spliterators.java",
                1845,
            ),
            Site::java_base(
                "java.util.stream.AbstractPipeline",
                "copyInto",
                "AbstractPipeline.java",
                509,
            ),
            Site::java_base(
                "java.util.stream.AbstractPipeline",
                "wrapAndCopyInto",
                "AbstractPipeline.java",
                499,
            ),
            Site::java_base(
                "java.util.stream.ForEachOps$ForEachOp",
                "evaluateSequential",
                "ForEachOps.java",
                150,
            ),
            Site::java_base(
                "java.util.stream.ForEachOps$ForEachOp$OfRef",
                "evaluateSequential",
                "ForEachOps.java",
                173,
            ),
            Site::java_base(
                "java.util.stream.AbstractPipeline",
                "evaluate",
                "AbstractPipeline.java",
                234,
            ),
            Site::java_base(
                "java.util.stream.ReferencePipeline",
                "forEach",
                "ReferencePipeline.java",
                596,
            ),
            site("doWork", 36),
        ],
    )
}

fn unsupportedStatistic(name: &str) -> Failure {
    let err = Failure(
        3,
        format!("java.lang.IllegalStateException: aggregations list missing key {name}"),
    );
    err.at_runtime(&[
        Site::new(
            "org.broadinstitute.hellbender.utils.Utils",
            "validate",
            "Utils.java",
            823,
        ),
        site("lambda$doWork$5", 50),
        Site::java_base(
            "java.util.stream.ReferencePipeline$3$1",
            "accept",
            "ReferencePipeline.java",
            197,
        ),
        Site::java_base(
            "java.util.HashMap$EntrySpliterator",
            "forEachRemaining",
            "HashMap.java",
            1850,
        ),
        Site::java_base(
            "java.util.stream.AbstractPipeline",
            "copyInto",
            "AbstractPipeline.java",
            509,
        ),
        Site::java_base(
            "java.util.stream.AbstractPipeline",
            "wrapAndCopyInto",
            "AbstractPipeline.java",
            499,
        ),
        Site::java_base(
            "java.util.stream.ReduceOps$ReduceOp",
            "evaluateSequential",
            "ReduceOps.java",
            921,
        ),
        Site::java_base(
            "java.util.stream.AbstractPipeline",
            "evaluate",
            "AbstractPipeline.java",
            234,
        ),
        Site::java_base(
            "java.util.stream.ReferencePipeline",
            "collect",
            "ReferencePipeline.java",
            682,
        ),
        site("doWork", 53),
    ])
}

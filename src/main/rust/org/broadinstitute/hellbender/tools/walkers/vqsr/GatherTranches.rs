//! Gather scattered VQSLOD tranches into truth sensitivity tranches.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{self as program, Argument, Cardinality},
    java_stack_trace::Site,
    variant_recalibrator_argument_collection::Mode,
    reference_types::{exception_if, text, Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};
use std::process::ExitCode;
const TOOL: &str = "GatherTranches";
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.vqsr.GatherTranches";
const FIELDS: &[Argument] = &[
    Argument {
        name: "input",
        short: "I",
        kind: "GATKPath",
        cardinality: Cardinality::ManyRequired,
        doc: "List of scattered tranches files",
    },
    // Bind the enum before tranche conversion and required-argument checks,
    // preserving Barclay's error precedence for simultaneous invalid arguments.
    Argument {
        name: "mode",
        short: "mode",
        kind: "Mode",
        cardinality: Cardinality::Required,
        doc: "Recalibration mode to employ",
    },
    Argument {
        name: "truth-sensitivity-tranche",
        short: "tranche",
        kind: "Double",
        cardinality: Cardinality::ReadFilter(program::ReadFilterField {
            owner: None,
            member: "TS_TRANCHES",
            default_value: "[100.0, 99.9, 99.0, 90.0]",
            collection: true,
            primitive: false,
            optional: true,
            expand: true,
            advanced: false,
            mutex: &[],
            allowed: &[],
        }),
        doc: "Truth sensitivity levels",
    },
    Argument {
        name: "output",
        short: "O",
        kind: "GATKPath",
        cardinality: Cardinality::Required,
        doc: "Output tranches file",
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
    mode: Option<Mode>,
    levels: Vec<f64>,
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
            mode: None,
            levels: vec![100.0, 99.9, 99.0, 90.0],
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
            if field.name == "input" {
                options.input = values;
                continue;
            }
            if field.name == "truth-sensitivity-tranche" {
                options.levels=values.into_iter().map(|raw|{
                    let s=env.new_string(&raw)?;
                    match env.call_static_method("java/lang/Double","parseDouble","(Ljava/lang/String;)D",&[(&s).into()]) {
                        Ok(value)=>Ok(value.d()?),
                        Err(e) => {
                          if exception_if(env,"java/lang/NumberFormatException")?.is_none(){return Err(e.into());}
                          Err(program::ArgumentExceptionSite::InvalidCollectionNumber.error(Failure(1,format!("Argument truth-sensitivity-tranche has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."))))
                        }
                    }
                }).collect::<HtsResult<_>>()?;
                continue;
            }
            let val = values.into_iter().next();
            let flag = val.as_ref().is_some_and(|v| v.eq_ignore_ascii_case("true"));
            match field.name {
                "mode" => {
                    if let Some(raw) = val {
                        options.mode = Some(Mode::valueOf(&raw).ok_or_else(|| {
                            program::ArgumentExceptionSite::InvalidEnum.error(Failure(1, format!(
                                "Argument mode has a bad value: {raw}. '{raw}' is not a valid value for Mode. Allowed values are Possible values: {{SNP, INDEL, BOTH}} "
                            )))
                        })?);
                    }
                }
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
            ("input", options.input.is_empty()),
            ("mode", options.mode.is_none()),
            ("output", options.output.is_none()),
        ] {
            if missing {
                let position = if name == "input" {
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
    program::warnOnToolStatus(env, OWNER, TOOL, program::ToolStatus::Beta)?;
    program::toolInfo(env, OWNER, "Initializing engine")?;
    program::toolInfo(env, OWNER, "Done initializing engine")?;
    let result = doWork(env, &options).map_err(|error| program::commandLineException(env, error));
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

fn gatherSite(line: i32) -> Site {
    Site::new(OWNER, "doWork", "GatherTranches.java", line)
}
fn readable(env: &mut JNIEnv, path: &JObject) -> HtsResult<()> {
    env.call_static_method(
        "htsjdk/samtools/util/IOUtil",
        "assertFileIsReadable",
        "(Ljava/nio/file/Path;)V",
        &[path.into()],
    )
    .map(|_| ())
    .map_err(|e| {
        // GATK validates the input Paths through a JDK stream before opening the output.
        let frames = [
            Site::java_base(
                "java.util.stream.ForEachOps$ForEachOp$OfRef",
                "accept",
                "ForEachOps.java",
                183,
            ),
            Site::java_base(
                "java.util.stream.ReferencePipeline$3$1",
                "accept",
                "ReferencePipeline.java",
                197,
            ),
            Site::java_base(
                "java.util.ArrayList$ArrayListSpliterator",
                "forEachRemaining",
                "ArrayList.java",
                1625,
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
            gatherSite(60),
        ];
        crate::java_stack_trace::diagnostic(env, e.into(), &frames)
    })
}
fn ioSite(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.io.IOUtils",
        method,
        "IOUtils.java",
        line,
    )
}
fn openError(env: &mut JNIEnv, raw: &str, error: Failure) -> Failure {
    let render = (|| -> HtsResult<Failure> {
        let mut error = error;
        for line in [73, 62, 54] {
            error = Site::new(
                "org.broadinstitute.hellbender.utils.text.XReadLines",
                "<init>",
                "XReadLines.java",
                line,
            )
            .propagates(env, error);
        }
        error = Site::new(
            "org.broadinstitute.hellbender.tools.walkers.vqsr.VQSLODTranche",
            "readTranches",
            "VQSLODTranche.java",
            87,
        )
        .propagates(env, error);
        error = gatherSite(67).propagates(env, error);
        if !env.exception_check()? {
            return Ok(error);
        }
        let cause = env.exception_occurred()?;
        env.exception_clear()?;
        if !env.is_instance_of(&cause, "java/io/IOException")? {
            env.throw(cause)?;
            return Ok(error);
        }
        let msg = format!("Couldn't read file {raw}. Error was: Error reading tranch input");
        let text = env.new_string(&msg)?;
        let wrapper = env.new_object(
            "java/lang/RuntimeException",
            "(Ljava/lang/String;Ljava/lang/Throwable;)V",
            &[(&text).into(), (&cause).into()],
        )?;
        gatherSite(75).attach(env, &wrapper)?;
        env.throw(jni::objects::JThrowable::from(wrapper))?;
        let full = program::runToolException(env, error, 150).1;
        let trace = full.replacen(
            "java.lang.RuntimeException:",
            "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile:",
            1,
        );
        Ok(crate::reference_types::DetailedFailure(2, msg, Some(trace)))
    })();
    render.unwrap_or_else(|e| e)
}
// Java try-with-resources preserves the original throwable and suppresses a concurrent close failure.
fn close<T>(env: &mut JNIEnv, resource: &JObject, body: HtsResult<T>) -> HtsResult<T> {
    let original = if env.exception_check()? {
        let e = env.exception_occurred()?;
        env.exception_clear()?;
        Some(e)
    } else {
        None
    };
    let closed = env.call_method(resource, "close", "()V", &[]);
    if let Some(primary) = original {
        if env.exception_check()? {
            let suppressed = env.exception_occurred()?;
            env.exception_clear()?;
            env.call_method(
                &primary,
                "addSuppressed",
                "(Ljava/lang/Throwable;)V",
                &[(&suppressed).into()],
            )?;
        }
        env.throw(primary)?;
    }
    let result = body?;
    closed?;
    Ok(result)
}
fn reader<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<JObject<'j>> {
    let options = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
    let stream = env
        .call_static_method(
            "java/nio/file/Files",
            "newInputStream",
            "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/InputStream;",
            &[path.into(), (&options).into()],
        )
        .map_err(|e| ioSite("makeReaderMaybeGzipped", 384).propagates(env, e))?
        .l()?;
    let buffered = env.new_object(
        "java/io/BufferedInputStream",
        "(Ljava/io/InputStream;)V",
        &[(&stream).into()],
    )?;
    let stream = if text(env, path, "toString")?.ends_with(".gz") {
        let block = env
            .call_static_method(
                "htsjdk/samtools/util/BlockCompressedInputStream",
                "isValidFile",
                "(Ljava/io/InputStream;)Z",
                &[(&buffered).into()],
            )
            .map_err(|e| {
                let e = ioSite("makeZippedInputStream", 408).propagates(env, e);
                let e = ioSite("makeReaderMaybeGzipped", 395).propagates(env, e);
                ioSite("makeReaderMaybeGzipped", 386).propagates(env, e)
            })?
            .z()?;
        let class = if block {
            "htsjdk/samtools/util/BlockCompressedInputStream"
        } else {
            "java/util/zip/GZIPInputStream"
        };
        env.new_object(class, "(Ljava/io/InputStream;)V", &[(&buffered).into()])
            .map_err(|e| {
                let e = ioSite("makeZippedInputStream", if block { 409 } else { 411 })
                    .propagates(env, e);
                let e = ioSite("makeReaderMaybeGzipped", 395).propagates(env, e);
                ioSite("makeReaderMaybeGzipped", 386).propagates(env, e)
            })?
    } else {
        buffered
    };
    let input = env.new_object(
        "java/io/InputStreamReader",
        "(Ljava/io/InputStream;)V",
        &[(&stream).into()],
    )?;
    Ok(env.new_object(
        "java/io/BufferedReader",
        "(Ljava/io/Reader;)V",
        &[(&input).into()],
    )?)
}
fn print(env: &mut JNIEnv, stream: &JObject, text: &str) -> HtsResult<()> {
    let value = env.new_string(text)?;
    env.call_method(stream, "print", "(Ljava/lang/String;)V", &[(&value).into()])?;
    Ok(())
}
fn doWork(env: &mut JNIEnv, options: &Options) -> HtsResult<i32> {
    let result = (|| -> HtsResult<i32> {
        for input in &options.input {
            env.with_local_frame(16, |env| {
                let gatk = crate::gatk_path::parse(env, "input", input, None)?;
                let path = crate::gatk_path::toPath(env, &gatk)?;
                readable(env, &path)
            })?;
        }
        let stream = crate::gatk_path::getOutputStream(env, options.output.as_deref().unwrap())
            .map_err(|e| {
                let e = Site::new(
                    "org.broadinstitute.hellbender.engine.GATKPath",
                    "getOutputStream",
                    "GATKPath.java",
                    126,
                )
                .callback_error(env, e);
                gatherSite(62).propagates(env, e)
            })?;
        let out = env.new_object(
            "java/io/PrintStream",
            "(Ljava/io/OutputStream;)V",
            &[(&stream).into()],
        )?;
        let run = (|| -> HtsResult<i32> {
            let mut by_lod = std::collections::BTreeMap::new();
            for input in &options.input {
                let rows = env.with_local_frame(32, |env| -> HtsResult<_> {
                    let gatk = crate::gatk_path::parse(env, "input", input, None)?;
                    let path = crate::gatk_path::toPath(env, &gatk)?;
                    let rd = reader(env, &path).map_err(|e| openError(env, input, e))?;
                    let result =
                        crate::vqslod_tranche::readTranches(env, &rd, input).map_err(|e| {
                            if e.0 == 3 {
                                gatherSite(67).propagates(env, e)
                            } else {
                                e
                            }
                        });
                    close(env, &rd, result)
                })?;
                for t in rows {
                    by_lod
                        .entry(crate::vqslod_tranche::Lod(t.minVQSLod))
                        .or_insert_with(Vec::new)
                        .push(t);
                }
            }
            print(
                env,
                &out,
                crate::truth_sensitivity_tranche::TruthSensitivityTranche::printHeader(),
            )?;
            let mut levels = options.levels.clone();
            let mut gathered =
                crate::vqslod_tranche::mergeAndConvertTranches(env, &by_lod, &mut levels)
                    .map_err(|e| e.at_runtime(&[gatherSite(80)]))?;
            let rows = crate::tranche::tranchesString(
                env,
                &mut gathered,
                options.mode.expect("required mode checked while parsing"),
            )?;
            print(env, &out, &rows)?;
            Ok(0)
        })();
        close(env, &out, run)
    })();
    result.map_err(|e| {
        if e.0 == 3 {
            program::runToolException(env, e, 150)
        } else {
            e
        }
    })
}

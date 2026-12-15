//! Gather GetPileupSummaries shards in sequence dictionary order.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{self as program, Argument, Cardinality},
    pileup_summary::PileupSummary,
    reference_types::{exception_if, text, Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};
use std::process::ExitCode;
const TOOL: &str = "GatherPileupSummaries";
const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.contamination.GatherPileupSummaries";
const SUMMARY: &str =
    "Combine output files from GetPileupSummary in the order defined by a sequence dictionary";
const FIELDS: &[Argument] = &[
    Argument {
        name: "sequence-dictionary",
        short: "",
        kind: "File",
        doc: "sequence dictionary file",
        cardinality: Cardinality::Required,
    },
    Argument {
        name: "I",
        short: "",
        kind: "File",
        doc: "an output of PileupSummaryTable",
        cardinality: Cardinality::ManyRequired,
    },
    Argument {
        name: "O",
        short: "",
        kind: "File",
        doc: "output",
        cardinality: Cardinality::Required,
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
    dictionary: Option<String>,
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
            dictionary: None,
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
            if field.name == "I" {
                options.input = values;
                continue;
            }
            let val = values.into_iter().next();
            let flag = val.as_ref().is_some_and(|v| v.eq_ignore_ascii_case("true"));
            match field.name {
                "sequence-dictionary" => options.dictionary = val,
                "O" => options.output = val,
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
            ("sequence-dictionary", options.dictionary.is_none()),
            ("I", options.input.is_empty()),
            ("O", options.output.is_none()),
        ] {
            if missing {
                return Err(Failure(
                    1,
                    format!("Argument {name} was missing: Argument '{name}' is required"),
                ));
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
fn usage(env: &mut JNIEnv, config: &crate::gatk_config::GATKConfig) -> HtsResult<String> {
    program::getUsage(env, TOOL, SUMMARY, config, FIELDS, None)
}
fn instanceMain(env: &mut JNIEnv, raw: Vec<String>, embedded: bool) -> HtsResult<()> {
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    let visible = !embedded || crate::main_program::discoverProgramPackage(env)?;
    if raw
        .iter()
        .any(|v| matches!(v.as_str(), "-version" | "--version"))
    {
        return crate::main_program::print_version_to_system_out(env);
    }
    if !visible {
        return crate::main_program::unknownCommandInEmptyPackage(env, TOOL);
    }
    crate::logging_utils::initialize(env)?;
    let options = match program::parseDecodedArgs(env, FIELDS, raw) {
        Ok(program::ParsedArguments::Help) => {
            let help = usage(env, &config)?;
            let err = env
                .get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?
                .l()?;
            let text = env.new_string(help)?;
            env.call_method(err, "print", "(Ljava/lang/String;)V", &[(&text).into()])?;
            return system_line(env, "out", "Tool returned:\n0");
        }
        Ok(program::ParsedArguments::Version) => {
            let version = crate::runtime_utils::getVersion(env)?;
            system_line(env, "err", &format!("Version:{version}"))?;
            return system_line(env, "out", "Tool returned:\n0");
        }
        Ok(program::ParsedArguments::Values(values, _)) => Options::parse(env, &config, values),
        Err(e) => Err(e),
    };
    let options = match options {
        Err(e) if e.0 == 1 => {
            let help = usage(env, &config)?;
            system_line(env, "err", &help)?;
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
    let result = execute(env, &options).map_err(|error| program::commandLineException(env, error));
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

use crate::pileup_summary::{file, PileupSummaryComparator};
use std::cell::RefCell;
struct PileupSummaryFileComparator {
    comparator: PileupSummaryComparator,
    error: Option<Failure>,
}
thread_local! {static SORT:RefCell<Option<PileupSummaryFileComparator>>=const{RefCell::new(None)};}
impl PileupSummaryFileComparator {
    fn compare(&self, env: &mut JNIEnv, left: &JObject, right: &JObject) -> HtsResult<i32> {
        let first = |env: &mut JNIEnv, f: &JObject| -> HtsResult<PileupSummary> {
            let name = text(env, f, "toString")?;
            PileupSummary::readFromFile(env, &name)?
                .1
                .into_iter()
                .next()
                .ok_or_else(|| {
                    Failure(
                        3,
                        "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0"
                            .into(),
                    )
                })
        };
        let a = first(env, left)?;
        let b = first(env, right)?;
        Ok(self.comparator.compare(&a, &b) as i32)
    }
}
extern "system" fn compare(mut env: JNIEnv, _this: JObject, left: JObject, right: JObject) -> i32 {
    SORT.with_borrow_mut(|slot| {
        let Some(active) = slot.as_mut() else {
            let _ = env.throw_new("java/lang/IllegalStateException", "missing comparator");
            return 0;
        };
        match active.compare(&mut env, &left, &right) {
            Ok(n) => n,
            Err(e) => {
                active.error = Some(program::commandLineException(&mut env, e));
                let _ = env.throw_new("java/lang/RuntimeException", "pileup table read failed");
                0
            }
        }
    })
}
fn fileList<'j>(env: &mut JNIEnv<'j>, files: &[String]) -> HtsResult<JObject<'j>> {
    let list = env.new_object("java/util/ArrayList", "()V", &[])?;
    for name in files {
        let f = file(env, name)?;
        env.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[(&f).into()])?;
        env.delete_local_ref(f)?;
    }
    Ok(list)
}
fn callbacks<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    const CLASS: &str = "org/biocodecommons/rugatk/bridge/PileupSummaryFileComparator";
    let class = {
        static INSTALL: std::sync::Mutex<()> = std::sync::Mutex::new(());
        let _guard = INSTALL
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        match env.find_class(CLASS) {
            Ok(c) => c,
            Err(e) => {
                if exception_if(env, "java/lang/NoClassDefFoundError")?.is_none() {
                    return Err(e.into());
                }
                let loader = env
                    .call_static_method(
                        "java/lang/ClassLoader",
                        "getSystemClassLoader",
                        "()Ljava/lang/ClassLoader;",
                        &[],
                    )?
                    .l()?;
                let c = env.define_class(
                    CLASS,
                    &loader,
                    include_bytes!(concat!(
                        env!("OUT_DIR"),
                        "/PileupSummaryFileComparator.class"
                    )),
                )?;
                env.register_native_methods(
                    &c,
                    &[
                        jni::NativeMethod {
                            name: "compare".into(),
                            sig: "(Ljava/lang/Object;Ljava/lang/Object;)I".into(),
                            fn_ptr: compare as *mut std::ffi::c_void,
                        },
                        jni::NativeMethod {
                            name: "test".into(),
                            sig: "(Ljava/lang/Object;)Z".into(),
                            fn_ptr: nonempty as *mut std::ffi::c_void,
                        },
                    ],
                )?;
                c
            }
        }
    };
    Ok(env.new_object(class, "()V", &[])?)
}
fn sortFiles(
    env: &mut JNIEnv,
    files: &[String],
    comparator: PileupSummaryComparator,
) -> HtsResult<Vec<String>> {
    let list = fileList(env, files)?;
    let cmp = callbacks(env)?;
    let previous = SORT.replace(Some(PileupSummaryFileComparator {
        comparator,
        error: None,
    }));
    let r = env.call_static_method(
        "java/util/Collections",
        "sort",
        "(Ljava/util/List;Ljava/util/Comparator;)V",
        &[(&list).into(), (&cmp).into()],
    );
    let state = SORT.replace(previous);
    if let Some(e) = state.and_then(|v| v.error) {
        env.exception_clear()?;
        return Err(e);
    }
    r?;
    fileNames(env, &list)
}
fn fileNames(env: &mut JNIEnv, list: &JObject) -> HtsResult<Vec<String>> {
    let size = env.call_method(list, "size", "()I", &[])?.i()?;
    (0..size)
        .map(|i| {
            env.with_local_frame(8, |env| {
                let f = env
                    .call_method(list, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                    .l()?;
                text(env, &f, "toString")
            })
        })
        .collect()
}
thread_local! {static FILTER_ERROR:RefCell<Option<Failure>>=const{RefCell::new(None)};}
fn site(method: &'static str, line: i32) -> crate::java_stack_trace::Site {
    crate::java_stack_trace::Site::new(OWNER, method, "GatherPileupSummaries.java", line)
}
extern "system" fn nonempty(mut env: JNIEnv, _this: JObject, file: JObject) -> jni::sys::jboolean {
    let result = text(&mut env, &file, "toString")
        .and_then(|path| PileupSummary::readFromFile(&mut env, &path));
    match result {
        Ok((_, rows)) => u8::from(!rows.is_empty()),
        Err(e) => {
            let mut e = program::commandLineException(&mut env, e)
                .at_runtime(&[site("lambda$removeEmptyFiles$0", 49)]);
            if e.0 == 3 {
                let external = (|| -> HtsResult<()> {
                    use std::fmt::Write;
                    let throwable = env.new_object("java/lang/Throwable", "()V", &[])?;
                    let stack = jni::objects::JObjectArray::from(
                        env.call_method(
                            throwable,
                            "getStackTrace",
                            "()[Ljava/lang/StackTraceElement;",
                            &[],
                        )?
                        .l()?,
                    );
                    for i in 1..env.get_array_length(&stack)? {
                        let frame = env.get_object_array_element(&stack, i)?;
                        write!(e.1, "\n\tat {}", text(&mut env, &frame, "toString")?).unwrap();
                    }
                    Ok(())
                })();
                if let Err(f) = external {
                    e = f
                }
            }
            FILTER_ERROR.set(Some(e));
            let _ = env.throw_new("java/lang/RuntimeException", "pileup read failed");
            0
        }
    }
}
fn removeEmptyFiles(env: &mut JNIEnv, files: &[String]) -> HtsResult<Vec<String>> {
    let list = fileList(env, files)?;
    let stream = env
        .call_method(list, "stream", "()Ljava/util/stream/Stream;", &[])?
        .l()?;
    let pred = callbacks(env)?;
    let stream = env
        .call_method(
            stream,
            "filter",
            "(Ljava/util/function/Predicate;)Ljava/util/stream/Stream;",
            &[(&pred).into()],
        )?
        .l()?;
    let collector = env
        .call_static_method(
            "java/util/stream/Collectors",
            "toList",
            "()Ljava/util/stream/Collector;",
            &[],
        )?
        .l()?;
    let old = FILTER_ERROR.replace(None);
    let filtered = env.call_method(
        stream,
        "collect",
        "(Ljava/util/stream/Collector;)Ljava/lang/Object;",
        &[(&collector).into()],
    );
    if let Some(e) = FILTER_ERROR.replace(old) {
        env.exception_clear()?;
        return Err(e.at_runtime(&[site("removeEmptyFiles", 50)]));
    }
    let nonempty = fileNames(env, &filtered?.l()?)?;
    if nonempty.len() < files.len() {
        program::toolInfo(
            env,
            OWNER,
            &format!("Removed {} empty samples", files.len() - nonempty.len()),
        )?;
    }
    Ok(nonempty)
}
fn execute(env: &mut JNIEnv, options: &Options) -> HtsResult<String> {
    let mut run_line = 148;
    let result = (|| {
        program::toolInfo(env, OWNER, "Initializing engine")?;
        let f = file(env, options.dictionary.as_deref().unwrap_or_default())?;
        let absolute = text(env, &f, "getAbsolutePath")?;
        let dict = crate::reference_utils::loadFastaDictionaryFile(env, &absolute)
            .map_err(|e| site("onStartup", 37).propagates(env, e))?;
        program::toolInfo(env, OWNER, "Done initializing engine")?;
        run_line = 150;
        let files = removeEmptyFiles(env, &options.input)
            .map_err(|e| e.at_runtime(&[site("doWork", 42)]))?;
        let comparator = PileupSummaryComparator::fromSequenceDictionary(env, &dict)?;
        let files =
            sortFiles(env, &files, comparator).map_err(|e| e.at_runtime(&[site("doWork", 43)]))?;
        PileupSummary::writeFilesToFile(env, &files, options.output.as_deref().unwrap_or_default())
            .map_err(|e| e.at_runtime(&[site("doWork", 44)]))?;
        Ok(format!("Successfully merged {} samples", files.len()))
    })()
    .map_err(|e: Failure| {
        use crate::java_stack_trace::{diagnostic, Site};
        const CMD: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
        const MAIN: &str = "org.broadinstitute.hellbender.Main";
        if e.0 != 3 {
            return e;
        }
        diagnostic(
            env,
            e,
            &[
                Site::new(CMD, "runTool", "CommandLineProgram.java", run_line),
                Site::new(
                    CMD,
                    "instanceMainPostParseArgs",
                    "CommandLineProgram.java",
                    203,
                ),
                Site::new(CMD, "instanceMain", "CommandLineProgram.java", 222),
                Site::new(MAIN, "runCommandLineProgram", "Main.java", 166),
                Site::new(MAIN, "mainEntry", "Main.java", 209),
                Site::new(MAIN, "main", "Main.java", 306),
            ],
        )
    });
    let done = program::toolInfo(env, OWNER, "Shutting down engine");
    let message = result?;
    done?;
    Ok(message)
}

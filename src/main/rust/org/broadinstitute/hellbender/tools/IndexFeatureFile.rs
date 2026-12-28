//! IndexFeatureFile from GATK 4.7.0.0. Both backends use their IndexFactory
//! directly and accept the same single-tool worker arguments.
#![allow(non_snake_case)]
use std::process::ExitCode;
#[cfg(not(feature = "jvm-free"))]
use std::process::Command;
#[cfg(feature = "jvm-free")]
#[path = "IndexFeatureFile/native.rs"]
mod jvm_free;
#[cfg(feature = "jvm-free")]
pub use jvm_free::run_cli_os;
pub fn run_cli(args: &[String]) -> ExitCode {
    run_cli_os(args)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    let run = (|| -> Result<_, String> {
        crate::htsjdk_io::check_io_mode()?;
        let exe = std::env::current_exe()
            .map_err(|e| e.to_string())?
            .with_file_name(format!(
                "gatk-feature-index{}",
                std::env::consts::EXE_SUFFIX
            ));
        Command::new(exe)
            .args(args.iter().map(AsRef::as_ref))
            .status()
            .map_err(|e| format!("Cannot start the feature index worker: {e}"))
    })();
    match run {
        Ok(status) => ExitCode::from(
            status
                .code()
                .and_then(|n| u8::try_from(n).ok())
                .unwrap_or(1),
        ),
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
mod native {
    use crate::{
        feature_manager,
        reference_types::{hts_path, nio, text, Failure, HtsResult},
    };
    use jni::{
        errors::Error,
        objects::{JObject, JThrowable},
        JNIEnv,
    };
    use std::process::ExitCode;
    const FACTORY: &str = "htsjdk/tribble/index/IndexFactory";
    const OPTIMAL_GVCF_INDEX_BIN_SIZE: i32 = 128000;
    const GVCF_FILE_EXTENSION: &str = ".g.vcf";
    fn exception<'j>(env: &mut JNIEnv<'j>, errno: Error) -> HtsResult<JThrowable<'j>> {
        if !matches!(errno, Error::JavaException) {
            return Err(errno.into());
        }
        let exc = env.exception_occurred()?;
        env.exception_clear()?;
        Ok(exc)
    }
    fn uri(env: &mut JNIEnv, path: &JObject) -> HtsResult<String> {
        let u = env
            .call_method(path, "toUri", "()Ljava/net/URI;", &[])?
            .l()?;
        text(env, &u, "toString")
    }
    fn createAppropriateIndexInMemory<'j>(
        env: &mut JNIEnv<'j>,
        path: &JObject,
        input: &JObject,
        out: Option<&JObject>,
        codec: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let compressed = env
            .call_static_method(
                "htsjdk/samtools/util/IOUtil",
                "hasBlockCompressedExtension",
                "(Ljava/nio/file/Path;)Z",
                &[path.into()],
            )?
            .z()?;
        let result = if compressed {
            if let Some(out) = out {
                if !text(env, out, "getURIString")?.ends_with(".tbi") {
                    return Err(Failure(
                        2,
                        format!(
                            "The index for {} must be written to a file with a \".tbi\" extension",
                            text(env, input, "toString")?
                        ),
                    ));
                }
            }
            let kind = env
                .get_static_field(
                    "htsjdk/tribble/index/IndexFactory$IndexType",
                    "TABIX",
                    "Lhtsjdk/tribble/index/IndexFactory$IndexType;",
                )?
                .l()?;
            env.call_static_method(FACTORY,"createIndex","(Ljava/nio/file/Path;Lhtsjdk/tribble/FeatureCodec;Lhtsjdk/tribble/index/IndexFactory$IndexType;Lhtsjdk/samtools/SAMSequenceDictionary;)Lhtsjdk/tribble/index/Index;",&[path.into(),codec.into(),(&kind).into(),(&JObject::null()).into()])
        } else if text(env, input, "getURIString")?.ends_with(GVCF_FILE_EXTENSION) {
            env.call_static_method(FACTORY,"createLinearIndex","(Ljava/nio/file/Path;Lhtsjdk/tribble/FeatureCodec;I)Lhtsjdk/tribble/index/linear/LinearIndex;",&[path.into(),codec.into(),OPTIMAL_GVCF_INDEX_BIN_SIZE.into()])
        } else {
            let balance = env
                .get_static_field(
                    "htsjdk/tribble/index/IndexFactory$IndexBalanceApproach",
                    "FOR_SEEK_TIME",
                    "Lhtsjdk/tribble/index/IndexFactory$IndexBalanceApproach;",
                )?
                .l()?;
            env.call_static_method(FACTORY,"createDynamicIndex","(Ljava/nio/file/Path;Lhtsjdk/tribble/FeatureCodec;Lhtsjdk/tribble/index/IndexFactory$IndexBalanceApproach;)Lhtsjdk/tribble/index/Index;",&[path.into(),codec.into(),(&balance).into()])
        };
        match result {
            Ok(v) => Ok(v.l()?),
            Err(e) => Err(indexException(env, path, e)?),
        }
    }
    fn indexException(env: &mut JNIEnv, path: &JObject, e: Error) -> HtsResult<Failure> {
        let thrown = exception(env, e)?;
        if env.is_instance_of(&thrown, "htsjdk/tribble/TribbleException")? {
            let class = env
                .call_method(&thrown, "getClass", "()Ljava/lang/Class;", &[])?
                .l()?;
            let name = text(env, &class, "getCanonicalName")?;
            let message = text(env, &thrown, "getMessage")?;
            Ok(Failure(
                2,
                format!(
                    "Error while trying to create index for {}. Error was: {name}: {message}",
                    text(env, path, "toString")?
                ),
            ))
        } else {
            Ok(Failure(3, text(env, &thrown, "toString")?))
        }
    }
    fn determineFileName<'j>(
        env: &mut JNIEnv<'j>,
        input: &JObject,
        index: &JObject,
        out: Option<&JObject>,
    ) -> HtsResult<JObject<'j>> {
        if let Some(out) = out {
            return nio(env, out);
        }
        let method = if env.is_instance_of(index, "htsjdk/tribble/index/tabix/TabixIndex")? {
            "tabixIndexPath"
        } else {
            "indexPath"
        };
        Ok(env
            .call_static_method(
                "htsjdk/tribble/Tribble",
                method,
                "(Ljava/nio/file/Path;)Ljava/nio/file/Path;",
                &[input.into()],
            )?
            .l()?)
    }
    fn doWork(env: &mut JNIEnv, input: &str, output: Option<&str>) -> HtsResult<String> {
        let feature = hts_path(env, input)?;
        let path = nio(env, &feature)?;
        let output = output.map(|s| hts_path(env, s)).transpose()?;
        if !env
            .call_static_method(
                "java/nio/file/Files",
                "isReadable",
                "(Ljava/nio/file/Path;)Z",
                &[(&path).into()],
            )?
            .z()?
        {
            return Err(Failure(
                2,
                format!("Couldn't read file {}", uri(env, &path)?),
            ));
        }
        let codec = feature_manager::getCodecForFile(env, &path).map_err(|error| {
            if error.0 != 3 {
                return error;
            }
            let site = crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.tools.IndexFeatureFile", "doWork", "IndexFeatureFile.java", 73,
            );
            let error = site.propagates(env, error);
            program::runToolException(env, error, 150)
        })?;
        let index = match codec {
            feature_manager::Codec::Hts(codec) => {
                crate::progress_reporting_delegating_codec::withCodec(
                    env,
                    &codec,
                    |env, decorated| {
                        createAppropriateIndexInMemory(
                            env,
                            &path,
                            &feature,
                            output.as_ref(),
                            decorated,
                        )
                    },
                )?
            }
            feature_manager::Codec::Gatk(codec) => {
                match crate::index_lines::createIndex(env, &path, codec, &feature, output.as_ref())
                {
                    Ok(index) => index,
                    Err(_) if env.exception_check()? => {
                        return Err(indexException(env, &path, Error::JavaException)?)
                    }
                    Err(failure) => return Err(failure),
                }
            }
        };
        let dest = determineFileName(env, &path, &index, output.as_ref())?;
        let name = text(env, &dest, "toString")?;
        if let Err(e) = env.call_method(
            &index,
            "write",
            "(Ljava/nio/file/Path;)V",
            &[(&dest).into()],
        ) {
            let thrown = exception(env, e)?;
            return if env.is_instance_of(&thrown, "java/io/IOException")? {
                Err(Failure(2, format!("Could not write index to file {name}")))
            } else {
                Err(Failure(3, text(env, &thrown, "toString")?))
            };
        }
        Ok(name)
    }
    const TOOL: &str = "IndexFeatureFile";
    const OWNER: &str = "org.broadinstitute.hellbender.tools.IndexFeatureFile";
    const SUMMARY: &str = "Creates an index for a feature file, e.g. VCF or BED file.";
    use crate::command_line_program::{self as program, Argument, Cardinality};
    const FIELDS: &[Argument] = &[
        Argument { name: "input", short: "I", kind: "GATKPath", cardinality: Cardinality::Required,
                   doc: "Feature file (eg., VCF or BED file) to index. Must be in a tribble-supported format" },
        Argument { name: "output", short: "O", kind: "GATKPath", cardinality: Cardinality::Optional,
                   doc: "The output index file. If missing, the tool will create an index file in the same directory as the input file." },
        program::GATK_CONFIG_FILE, program::VERBOSITY, program::NIO_PROJECT_FOR_REQUESTER_PAYS,
        program::NIO_MAX_REOPENS, program::QUIET, program::tmpDir, program::useJdkDeflater, program::useJdkInflater,
    ];

    struct Options {
        input: String,
        output: Option<String>,
        quiet: bool,
        tmp: Option<String>,
        level: Option<String>,
        retries: i32,
        payer: Option<String>,
        jdk_deflater: bool,
        jdk_inflater: bool,
    }

    impl Options {
        fn parse(
            env: &mut JNIEnv,
            config: &crate::gatk_config::GATKConfig,
            values: Vec<(&Argument, Vec<String>)>,
        ) -> HtsResult<Self> {
            let mut input = None;
            let mut options = Self {
                input: String::new(),
                output: None,
                quiet: false,
                tmp: None,
                level: Some("INFO".into()),
                retries: config.gcsMaxRetries(),
                payer: Some(config.gcsProjectForRequesterPays().to_owned()),
                jdk_deflater: false,
                jdk_inflater: false,
            };
            for (field, values) in values {
                program::validateGATKPaths(env, field, &values)?;
                let value = values.into_iter().next();
                let flag = value
                    .as_deref()
                    .is_some_and(|v| v.eq_ignore_ascii_case("true"));
                match field.name {
                    "input" => input = value,
                    "output" => options.output = value,
                    "QUIET" => options.quiet = flag,
                    "tmp-dir" => options.tmp = value,
                    "verbosity" => {
                        options.level = program::verbosityValue(env, field, value.as_deref())?
                    }
                    "gcs-max-retries" => {
                        options.retries = program::integerValue(env, field, value.as_deref())?
                    }
                    "gcs-project-for-requester-pays" => options.payer = value,
                    "use-jdk-deflater" => options.jdk_deflater = flag,
                    "use-jdk-inflater" => options.jdk_inflater = flag,
                    _ => {}
                }
            }
            options.input = input.ok_or_else(|| {
                Failure(
                    1,
                    "Argument input was missing: Argument 'input' is required".into(),
                )
            })?;
            Ok(options)
        }
    }

    fn write(env: &mut JNIEnv, field: &str, method: &str, value: &str) -> HtsResult<()> {
        let stream = env
            .get_static_field("java/lang/System", field, "Ljava/io/PrintStream;")?
            .l()?;
        let value = env.new_string(value)?;
        env.call_method(stream, method, "(Ljava/lang/String;)V", &[(&value).into()])?;
        Ok(())
    }

    fn instanceMain(env: &mut JNIEnv, args: &[std::ffi::OsString]) -> HtsResult<()> {
        let raw = program::platformArguments(env, args)?;
        let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
        crate::logging_utils::initialize(env)?;
        let options = match program::parseDecodedArgs(env, FIELDS, raw) {
            Ok(program::ParsedArguments::Help) => {
                let usage = program::getUsage(env, TOOL, SUMMARY, &config, FIELDS, None)?;
                write(env, "err", "print", &usage)?;
                return write(env, "out", "println", "Tool returned:\n0");
            }
            Ok(program::ParsedArguments::Version) => {
                let version = crate::runtime_utils::getVersion(env)?;
                write(env, "err", "println", &format!("Version:{version}"))?;
                return write(env, "out", "println", "Tool returned:\n0");
            }
            Ok(program::ParsedArguments::Values(values, _)) => Options::parse(env, &config, values),
            Err(error) => Err(error),
        };
        let options = match options {
            Err(error @ crate::reference_types::DetailedFailure(1, _, _)) => {
                let usage = program::getUsage(env, TOOL, SUMMARY, &config, FIELDS, None)?;
                write(env, "err", "println", &usage)?;
                return Err(error);
            }
            other => other?,
        };
        let start = program::now(env)?;
        let level = options.level.as_deref().unwrap_or("");
        crate::logging_utils::setLoggingLevel(env, level)?;
        program::instanceMainPostParseArgs(
            env,
            OWNER,
            options.tmp.as_deref(),
            options.jdk_deflater,
            options.jdk_inflater,
        )?;
        crate::bucket_utils::setGlobalNIODefaultOptions(
            env,
            options.retries,
            options.payer.as_deref(),
        )?;
        if !options.quiet {
            if let Err(error) = program::printStartupMessage(
                env,
                OWNER,
                &start,
                options.retries,
                options.payer.as_deref(),
                level,
                &config,
            ) {
                if crate::reference_types::exception_if(env, "java/lang/Exception")?.is_none() {
                    return Err(error);
                }
            }
        }
        let result = (|| {
            program::toolInfo(env, OWNER, "Initializing engine")?;
            program::toolInfo(env, OWNER, "Done initializing engine")?;
            let name = doWork(env, &options.input, options.output.as_deref())?;
            program::toolInfo(env, OWNER, &format!("Successfully wrote index to {name}"))?;
            Ok(name)
        })()
        .map_err(|error| program::commandLineException(env, error));
        let shutdown = program::toolInfo(env, OWNER, "Shutting down engine");
        let completion = if options.quiet {
            Ok(())
        } else {
            program::printCompletion(env, OWNER, &start)
        };
        let name = result?;
        shutdown?;
        completion?;
        write(env, "out", "println", &format!("Tool returned:\n{name}"))
    }

    pub fn worker_os(args: &[std::ffi::OsString]) -> ExitCode {
        let run = crate::read_runtime::with_feature_index_jvm(|env| {
            let thread = env
                .call_static_method(
                    "java/lang/Thread",
                    "currentThread",
                    "()Ljava/lang/Thread;",
                    &[],
                )?
                .l()?;
            let loader = env
                .call_static_method(
                    "java/lang/ClassLoader",
                    "getSystemClassLoader",
                    "()Ljava/lang/ClassLoader;",
                    &[],
                )?
                .l()?;
            env.call_method(
                thread,
                "setContextClassLoader",
                "(Ljava/lang/ClassLoader;)V",
                &[(&loader).into()],
            )?;
            match instanceMain(env, args).map_err(|e| program::commandLineException(env, e)) {
                Ok(()) => Ok(ExitCode::SUCCESS),
                Err(crate::reference_types::DetailedFailure(code, reason, trace)) => {
                    let msg = program::diagnosticMessage(env, code, reason, trace);
                    program::printErrorLine(env, &msg)?;
                    Ok(ExitCode::from(code))
                }
            }
        });
        match run {
            Ok(code) => code,
            Err(crate::reference_types::DetailedFailure(code, message, _)) => {
                eprintln!("{message}");
                ExitCode::from(code)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::worker_os;

// Keep the dedicated JNI worker available in the compatibility build,
// including when both backends are compiled into the same package.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub fn worker_os(args: &[std::ffi::OsString]) -> ExitCode {
    run_cli_os(args)
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub fn worker(args: &[String]) -> ExitCode {
    run_cli_os(args)
}

#[cfg(feature = "htsjdk-jni")]
pub fn worker(args: &[String]) -> ExitCode {
    worker_os(
        &args
            .iter()
            .map(std::ffi::OsString::from)
            .collect::<Vec<_>>(),
    )
}

//! IndexFeatureFile from GATK 4.7.0.0. The release HTSJDK IndexFactory creates and writes the index.
#![allow(non_snake_case)]
use std::process::{Command, ExitCode};
pub fn run_cli(args: &[String]) -> ExitCode {
    let run = (|| -> Result<_, String> {
        crate::htsjdk_io::check_io_mode()?;
        let exe = std::env::current_exe()
            .map_err(|e| e.to_string())?
            .with_file_name(format!(
                "gatk-feature-index{}",
                std::env::consts::EXE_SUFFIX
            ));
        Command::new(exe)
            .args(args)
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
        let codec = feature_manager::getCodecForFile(env, &path)?;
        let index = match codec {
            feature_manager::Codec::Hts(codec) => {
                createAppropriateIndexInMemory(env, &path, &feature, output.as_ref(), &codec)?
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
    fn arguments(args: &[String]) -> HtsResult<(&str, Option<&str>)> {
        let (mut input, mut output) = (None, None);
        let mut flags = args.iter();
        while let Some(flag) = flags.next() {
            let (flag, v) = flag
                .split_once('=')
                .map_or((flag.as_str(), None), |(a, b)| (a, Some(b)));
            let (slot, name) = match flag {
                "-I" | "--input" => (&mut input, "I/input"),
                "-O" | "--output" => (&mut output, "O/output"),
                _ => return Err(Failure(1, format!("Unknown argument {flag}"))),
            };
            let v = v
                .or_else(|| flags.next().map(String::as_str))
                .ok_or_else(|| Failure(1, format!("{flag} requires a value")))?;
            if slot.replace(v).is_some() {
                return Err(Failure(1,format!("Illegal argument value: Argument '{name}' cannot be specified more than once.")));
            }
        }
        Ok((
            input.ok_or_else(|| {
                Failure(
                    1,
                    "Argument input was missing: Argument 'input' is required".into(),
                )
            })?,
            output,
        ))
    }
    pub fn worker(args: &[String]) -> ExitCode {
        let result = arguments(args).and_then(|(i, o)| {
            crate::read_runtime::with_feature_index_jvm(|env| doWork(env, i, o))
        });
        match result {
            Ok(name) => {
                println!("Tool returned:\n{name}");
                ExitCode::SUCCESS
            }
            Err(Failure(code, message)) => {
                if code <= 2 {
                    eprintln!("A USER ERROR has occurred: {message}")
                } else {
                    eprintln!("{message}")
                }
                ExitCode::from(code)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::worker;

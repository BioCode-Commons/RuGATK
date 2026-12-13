//! Rust orchestration of the HTSJDK writer used by FastaReferenceMaker.
#[path = "pinned_jvm.rs"]
mod pinned_jvm;

use jni::{
    errors::{Error, Result as JniResult},
    objects::{JObject, JString},
    InitArgsBuilder, JNIEnv, JNIVersion, JavaVM,
};
use std::{
    env,
    io::{self, Read},
    path::{Path, PathBuf},
    process::ExitCode,
};

const BUILDER: &str = "htsjdk/samtools/reference/FastaReferenceWriterBuilder";

fn open<'l>(env: &mut JNIEnv<'l>, paths: &[String], width: i32) -> JniResult<JObject<'l>> {
    let builder = env.new_object(BUILDER, "()V", &[])?;
    let rest = env.new_object_array(0, "java/lang/String", JObject::null())?;
    for (method, path) in ["setFastaFile", "setIndexFile", "setDictFile"]
        .iter()
        .zip(paths)
    {
        let name = env.new_string(path)?;
        let path = env
            .call_static_method(
                "java/nio/file/Path",
                "of",
                "(Ljava/lang/String;[Ljava/lang/String;)Ljava/nio/file/Path;",
                &[(&name).into(), (&rest).into()],
            )?
            .l()?;
        env.call_method(
            &builder,
            *method,
            "(Ljava/nio/file/Path;)Lhtsjdk/samtools/reference/FastaReferenceWriterBuilder;",
            &[(&path).into()],
        )?;
    }
    env.call_method(
        &builder,
        "setBasesPerLine",
        "(I)Lhtsjdk/samtools/reference/FastaReferenceWriterBuilder;",
        &[width.into()],
    )?;
    env.call_method(
        &builder,
        "build",
        "()Lhtsjdk/samtools/reference/FastaReferenceWriter;",
        &[],
    )?
    .l()
}

fn field(input: &mut impl Read) -> io::Result<Vec<u8>> {
    let mut size = [0; 4];
    input.read_exact(&mut size)?;
    let length = i32::from_be_bytes(size);
    if length <= 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "expected nonempty FASTA writer field",
        ));
    }
    let mut result = Vec::new();
    result
        .try_reserve_exact(length as usize)
        .map_err(io::Error::other)?;
    result.resize(length as usize, 0);
    input.read_exact(&mut result)?;
    Ok(result)
}

fn write_records(env: &mut JNIEnv, writer: &JObject, width: i32, count: i32) -> Result<(), String> {
    let mut input = io::BufReader::new(io::stdin().lock());
    for index in 1..=count {
        let description = String::from_utf8(field(&mut input).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        let bases = field(&mut input).map_err(|e| e.to_string())?;
        env.with_local_frame(8, |env| {
            let name = env.new_string(index.to_string())?;
            let description = env.new_string(description)?;
            let bases = env.byte_array_from_slice(&bases)?;
            env.call_method(writer, "appendSequence",
                "(Ljava/lang/String;Ljava/lang/String;I[B)Lhtsjdk/samtools/reference/FastaReferenceWriter;",
                &[(&name).into(), (&description).into(), width.into(), (&bases).into()])?;
            Ok::<_, Error>(())
        }).map_err(|e| diagnostic(env, e))?;
    }
    let mut tail = [0];
    if input.read(&mut tail).map_err(|e| e.to_string())? != 0 {
        return Err("extra FASTA writer input".into());
    }
    Ok(())
}

fn diagnostic(env: &mut JNIEnv, error: Error) -> String {
    if !matches!(error, Error::JavaException) {
        return error.to_string();
    }
    let detail = (|| -> JniResult<String> {
        let pending = env.exception_occurred()?;
        env.exception_clear()?;
        let message = JString::from(
            env.call_method(&pending, "toString", "()Ljava/lang/String;", &[])?
                .l()?,
        );
        let text: String = env.get_string(&message)?.into();
        Ok(text)
    })();
    detail.unwrap_or_else(|e| e.to_string())
}

const RELEASE_LOCK: &str = include_str!("reference-release.sha256");

fn writer_classpath() -> Result<String, String> {
    if let Some(dir) = env::var_os("RUGATK_REFERENCE_HTSJDK_DIR") {
        return pinned_jvm::verified_classpath(Path::new(&dir), RELEASE_LOCK);
    }
    let location = match env::var_os("RUGATK_BRIDGE_JAR") {
        Some(path) => PathBuf::from(path),
        None => env::current_exe().map_err(|e| e.to_string())?,
    };
    let dir = location
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    pinned_jvm::verified_classpath(dir, RELEASE_LOCK)
}

fn write() -> Result<(), String> {
    let args: Vec<_> = env::args().skip(1).collect();
    let [_, _, _, width, count] = args.as_slice() else {
        return Err("expected FASTA, FAI, dictionary, width and count".into());
    };
    let width = width.parse::<i32>().map_err(|e| e.to_string())?;
    let count = count.parse::<i32>().map_err(|e| e.to_string())?;
    if count < 0 {
        return Err("negative FASTA sequence count".into());
    }
    let classpath = writer_classpath()?;
    let option = format!("-Djava.class.path={classpath}");
    let init = InitArgsBuilder::new()
        .version(JNIVersion::V8)
        .option(&option)
        .option("-Dsamjdk.use_async_io_read_samtools=false")
        .option("-Dsamjdk.use_async_io_write_samtools=true")
        .option("-Dsamjdk.use_async_io_write_tribble=false")
        .option("-Dsamjdk.compression_level=2")
        .build()
        .map_err(|e| e.to_string())?;
    let jvm = JavaVM::new(init).map_err(|e| e.to_string())?;
    let mut env = jvm.attach_current_thread().map_err(|e| e.to_string())?;
    let key = env
        .new_string("java.class.path")
        .map_err(|e| e.to_string())?;
    let actual = env
        .call_static_method(
            "java/lang/System",
            "getProperty",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into()],
        )
        .and_then(|s| s.l())
        .map_err(|e| diagnostic(&mut env, e))?;
    let actual: String = env
        .get_string(&JString::from(actual))
        .map_err(|e| e.to_string())?
        .into();
    if actual != classpath {
        return Err("JVM classpath differs from the verified HTSJDK classpath".into());
    }
    let writer = open(&mut env, &args[..3], width).map_err(|e| diagnostic(&mut env, e))?;
    let result = write_records(&mut env, &writer, width, count);
    let closed = match env.call_method(&writer, "close", "()V", &[]) {
        Ok(_) => Ok(()),
        Err(Error::JavaException) if count == 0 => {
            // GATK FastaReferenceMaker.closeTool() catches IllegalStateException for an empty writer.
            let pending = env.exception_occurred().map_err(|e| e.to_string())?;
            env.exception_clear().map_err(|e| e.to_string())?;
            if env
                .is_instance_of(&pending, "java/lang/IllegalStateException")
                .map_err(|e| e.to_string())?
            {
                Ok(())
            } else {
                env.throw(pending).map_err(|e| e.to_string())?;
                Err(diagnostic(&mut env, Error::JavaException))
            }
        }
        Err(error) => Err(diagnostic(&mut env, error)),
    };
    result.and(closed)
}

fn main() -> ExitCode {
    match write() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

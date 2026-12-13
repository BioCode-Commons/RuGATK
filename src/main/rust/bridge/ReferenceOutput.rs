//! Rust orchestration of the HTSJDK writer used by FastaReferenceMaker.
#[path = "reference_jvm.rs"]
mod reference_jvm;
use reference_jvm::{diagnostic, nio_path, with_jvm};

use jni::{
    errors::{Error, Result as JniResult},
    objects::JObject,
    JNIEnv,
};
use std::{
    env,
    io::{self, Read},
    process::ExitCode,
};

const BUILDER: &str = "htsjdk/samtools/reference/FastaReferenceWriterBuilder";

fn open<'l>(env: &mut JNIEnv<'l>, paths: &[String], width: i32) -> JniResult<JObject<'l>> {
    let builder = env.new_object(BUILDER, "()V", &[])?;
    for (method, path) in ["setFastaFile", "setIndexFile", "setDictFile"]
        .iter()
        .zip(paths)
    {
        let path = nio_path(env, path)?;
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
    with_jvm(|env| write_to(env, &args[..3], width, count))
}

fn write_to(env: &mut JNIEnv, paths: &[String], width: i32, count: i32) -> Result<(), String> {
    let writer = open(env, paths, width).map_err(|e| diagnostic(env, e))?;
    let result = write_records(env, &writer, width, count);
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
                Err(diagnostic(env, Error::JavaException))
            }
        }
        Err(error) => Err(diagnostic(env, error)),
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

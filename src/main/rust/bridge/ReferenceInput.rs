//! Indexed FASTA dictionary and ordered raw slices from the original HTSJDK reader.
use gatk_rs::cached_reference::{checkFastaPath, FastaError};
#[path = "reference_jvm.rs"]
mod reference_jvm;

use jni::{
    errors::Error,
    objects::{JByteArray, JObject, JString},
    JNIEnv,
};
use reference_jvm::{diagnostic, nio_path, with_jvm};
use std::{
    env,
    io::{self, Write},
    process::ExitCode,
};

fn dictionary(env: &mut JNIEnv, reference: &JObject, out: &mut dyn Write) -> Result<(), String> {
    let dict = env
        .call_method(
            reference,
            "getSequenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[],
        )
        .and_then(|v| v.l())
        .map_err(|e| diagnostic(env, e))?;
    if dict.is_null()
        || env
            .call_method(&dict, "isEmpty", "()Z", &[])
            .and_then(|v| v.z())
            .map_err(|e| diagnostic(env, e))?
    {
        return Err(
            "java.lang.IllegalArgumentException: FASTA input must have a dictionary".into(),
        );
    }
    let list = env
        .call_method(&dict, "getSequences", "()Ljava/util/List;", &[])
        .and_then(|v| v.l())
        .map_err(|e| diagnostic(env, e))?;
    let count = env
        .call_method(&list, "size", "()I", &[])
        .and_then(|v| v.i())
        .map_err(|e| diagnostic(env, e))?;
    for index in 0..count {
        let (name, length) = env
            .with_local_frame(8, |env| {
                let rec = env
                    .call_method(&list, "get", "(I)Ljava/lang/Object;", &[index.into()])?
                    .l()?;
                let name = JString::from(
                    env.call_method(&rec, "getSequenceName", "()Ljava/lang/String;", &[])?
                        .l()?,
                );
                let name: String = env.get_string(&name)?.into();
                let length = env
                    .call_method(&rec, "getSequenceLength", "()I", &[])?
                    .i()?;
                Ok::<_, Error>((name, length))
            })
            .map_err(|e| diagnostic(env, e))?;
        writeln!(out, "{name}\t{length}").map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn slices(
    env: &mut JNIEnv,
    reference: &JObject,
    triples: &[String],
    out: &mut dyn Write,
) -> Result<(), String> {
    let mut signed = vec![0i8; 65536];
    let mut bytes = vec![0u8; 65536];
    for iv in triples.chunks(3) {
        let mut coordinate = |value: &str| {
            env.with_local_frame(4, |env| {
                let value = env.new_string(value)?;
                env.call_static_method(
                    "java/lang/Long",
                    "parseLong",
                    "(Ljava/lang/String;)J",
                    &[(&value).into()],
                )?
                .j()
            })
            .map_err(|e| diagnostic(env, e))
        };
        let start = coordinate(&iv[1])?;
        let end = coordinate(&iv[2])?;
        let name = env.new_string(&iv[0]).map_err(|e| diagnostic(env, e))?;
        let seq = env
            .call_method(
                reference,
                "getSubsequenceAt",
                "(Ljava/lang/String;JJ)Lhtsjdk/samtools/reference/ReferenceSequence;",
                &[(&name).into(), start.into(), end.into()],
            )
            .and_then(|v| v.l())
            .map_err(|e| diagnostic(env, e))?;
        let array = env
            .call_method(&seq, "getBases", "()[B", &[])
            .and_then(|v| v.l())
            .map(JByteArray::from)
            .map_err(|e| diagnostic(env, e))?;
        let length = env
            .get_array_length(&array)
            .map_err(|e| diagnostic(env, e))?;
        if i64::from(length) != end.wrapping_sub(start).wrapping_add(1) {
            return Err("java.lang.IllegalStateException: truncated HTSJDK reference slice".into());
        }
        let mut offset = 0;
        while offset < length {
            let n = (length - offset).min(signed.len() as i32) as usize;
            env.get_byte_array_region(&array, offset, &mut signed[..n])
                .map_err(|e| diagnostic(env, e))?;
            for (to, &from) in bytes[..n].iter_mut().zip(&signed[..n]) {
                *to = from as u8;
            }
            out.write_all(&bytes[..n]).map_err(|e| e.to_string())?;
            offset += n as i32;
        }
        env.delete_local_ref(array)
            .map_err(|e| diagnostic(env, e))?;
        env.delete_local_ref(seq).map_err(|e| diagnostic(env, e))?;
        env.delete_local_ref(name).map_err(|e| diagnostic(env, e))?;
    }
    Ok(())
}

fn read() -> Result<ExitCode, String> {
    let args: Vec<_> = env::args().skip(1).collect();
    if let Some((tool, options)) = args.split_first() {
        match tool.as_str() {
            "CountBasesInReference" => {
                let options=std::env::args_os().skip(2).collect::<Vec<_>>();
                return Ok(gatk_rs::count_bases_in_reference::run_os(&options));
            }
            "CompareIntervalLists" => {
                return reference_jvm::with_tool_dependencies(
                    reference_jvm::pinned_jvm::READ_COMMAND,
                    false,
                    |env| Ok(gatk_rs::compare_interval_lists::run_worker(env, options)),
                )
            }
            _ => {}
        }
    }
    let [path, operation, rest @ ..] = args.as_slice() else {
        return Err("java.lang.IllegalArgumentException: expected FASTA path and operation".into());
    };
    with_jvm(|env| {
        let path = nio_path(env, path).map_err(|e| diagnostic(env, e))?;
        if operation == "checked-dictionary" && rest.is_empty() {
            match checkFastaPath(env, &path) {
                Ok(()) => {}
                Err(FastaError::Gatk { message, .. }) => {
                    writeln!(io::stdout().lock(), "{message}").map_err(|e| e.to_string())?;
                    return Ok(ExitCode::from(2));
                }
                Err(FastaError::Java(error)) => return Err(diagnostic(env, error)),
            }
        }
        let reference = env
            .call_static_method(
                "htsjdk/samtools/reference/ReferenceSequenceFileFactory",
                "getReferenceSequenceFile",
                "(Ljava/nio/file/Path;)Lhtsjdk/samtools/reference/ReferenceSequenceFile;",
                &[(&path).into()],
            )
            .and_then(|v| v.l())
            .map_err(|e| diagnostic(env, e))?;
        let mut out = io::BufWriter::new(io::stdout().lock());
        let result = (|| {
            if !env
                .call_method(&reference, "isIndexed", "()Z", &[])
                .and_then(|v| v.z())
                .map_err(|e| diagnostic(env, e))?
            {
                return Err(
                    "java.lang.IllegalArgumentException: FASTA input must have an index".into(),
                );
            }
            match operation.as_str() {
                "dictionary" | "checked-dictionary" if rest.is_empty() => {
                    dictionary(env, &reference, &mut out)
                }
                "slices" if rest.len() % 3 == 0 => slices(env, &reference, rest, &mut out),
                _ => Err(
                    "java.lang.IllegalArgumentException: invalid reference input operation".into(),
                ),
            }
        })();
        let flushed = out.flush().map_err(|e| e.to_string());
        let closed = env
            .call_method(&reference, "close", "()V", &[])
            .map(|_| ())
            .map_err(|e| diagnostic(env, e));
        result.and(flushed).and(closed).map(|_| ExitCode::SUCCESS)
    })
}

fn main() -> ExitCode {
    match read() {
        Ok(code) => code,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

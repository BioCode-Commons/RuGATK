//! The GATK BCI reader's header path. The stream, modified UTF decoding,
//! sequence records and dictionary retain the release HTSJDK and JDK semantics.
#![allow(non_snake_case)]
use crate::reference_types::{exception_if, text, Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};

const FILE_POINTER_OFFSET: usize = 22;
// BGZF's 28-byte empty terminator plus the GATK 12-byte "IP" subfield.
const EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER: [u8; 40] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 18, 0, 66, 67, 2, 0, 39, 0, 73, 80, 8, 0, 1, 2, 3, 4, 5, 6,
    7, 8, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];
fn ioError<T>(env: &mut JNIEnv, result: HtsResult<T>, message: String) -> HtsResult<T> {
    match result {
        Err(_) if exception_if(env, "java/io/IOException")?.is_some() => Err(Failure(2, message)),
        other => other,
    }
}
fn findIndexFilePointer(env: &mut JNIEnv, ss: &JObject, path: &str) -> HtsResult<i64> {
    let block = (|| -> HtsResult<Vec<u8>> {
        let end = env.call_method(ss, "length", "()J", &[])?.j()?;
        env.call_method(ss, "seek", "(J)V", &[(end - 40).into()])?;
        let block = env.new_byte_array(40)?;
        env.call_method(ss, "readFully", "([B)V", &[(&block).into()])?;
        env.call_method(ss, "seek", "(J)V", &[0_i64.into()])?;
        Ok(env.convert_byte_array(block)?)
    })();
    let block = ioError(
        env,
        block,
        format!("unable to read final bgzip block from {path}"),
    )?;
    let ptr = FILE_POINTER_OFFSET..FILE_POINTER_OFFSET + 8;
    if block[..ptr.start] != EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER[..ptr.start]
        || block[ptr.end..] != EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER[ptr.end..]
    {
        return Err(Failure(
            2,
            format!("unable to recover index pointer from final block of {path}"),
        ));
    }
    Ok(i64::from_le_bytes(
        block[ptr].try_into().expect("index pointer is eight bytes"),
    ))
}
fn readHeader(env: &mut JNIEnv, dis: &JObject) -> HtsResult<String> {
    let name = text(env, dis, "readUTF")?;
    let _version = text(env, dis, "readUTF")?;
    let n = env.call_method(dis, "readInt", "()I", &[])?.i()?;
    // The original validates the initial capacity even for a malformed negative count.
    let samples = env.new_object("java/util/ArrayList", "(I)V", &[n.into()])?;
    for _ in 0..n {
        env.with_local_frame(4, |env| -> HtsResult<()> {
            let s = env
                .call_method(dis, "readUTF", "()Ljava/lang/String;", &[])?
                .l()?;
            env.call_method(&samples, "add", "(Ljava/lang/Object;)Z", &[(&s).into()])?;
            Ok(())
        })?;
    }
    let n = env.call_method(dis, "readInt", "()I", &[])?.i()?;
    let sequences = env.new_object("java/util/ArrayList", "(I)V", &[n.into()])?;
    for _ in 0..n {
        env.with_local_frame(5, |env| -> HtsResult<()> {
            let n = env.call_method(dis, "readInt", "()I", &[])?.i()?;
            let s = env
                .call_method(dis, "readUTF", "()Ljava/lang/String;", &[])?
                .l()?;
            let record = env.new_object(
                "htsjdk/samtools/SAMSequenceRecord",
                "(Ljava/lang/String;I)V",
                &[(&s).into(), n.into()],
            )?;
            env.call_method(
                &sequences,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&record).into()],
            )?;
            Ok(())
        })?;
    }
    env.new_object(
        "htsjdk/samtools/SAMSequenceDictionary",
        "(Ljava/util/List;)V",
        &[(&sequences).into()],
    )?;
    Ok(name)
}
pub(crate) fn readFeatureHeader(env: &mut JNIEnv, path: &str, expected: &str) -> HtsResult<()> {
    let raw = env.new_string(path)?;
    let factory = env
        .call_static_method(
            "htsjdk/samtools/seekablestream/SeekableStreamFactory",
            "getInstance",
            "()Lhtsjdk/samtools/seekablestream/ISeekableStreamFactory;",
            &[],
        )?
        .l()?;
    let opened = env
        .call_method(
            factory,
            "getStreamFor",
            "(Ljava/lang/String;)Lhtsjdk/samtools/seekablestream/SeekableStream;",
            &[(&raw).into()],
        )
        .and_then(|v| v.l())
        .map_err(Into::into);
    let ss = ioError(env, opened, format!("unable to open {path}"))?;
    findIndexFilePointer(env, &ss, path)?;
    let stream = env.new_object(
        "htsjdk/samtools/seekablestream/SeekableBufferedStream",
        "(Lhtsjdk/samtools/seekablestream/SeekableStream;)V",
        &[(&ss).into()],
    )?;
    let block = env.new_object(
        "htsjdk/samtools/util/BlockCompressedInputStream",
        "(Lhtsjdk/samtools/seekablestream/SeekableStream;)V",
        &[(&stream).into()],
    )?;
    let dis = env.new_object(
        "java/io/DataInputStream",
        "(Ljava/io/InputStream;)V",
        &[(&block).into()],
    )?;
    let header = readHeader(env, &dis);
    let name = ioError(env, header, format!("can't read header from {path}"))?;
    env.call_method(&block, "getPosition", "()J", &[])?;
    if name != expected {
        return Err(Failure(
            2,
            format!("can't use {path} to read {expected} features -- it contains {name} features"),
        ));
    }
    let closed = env
        .call_method(dis, "close", "()V", &[])
        .map(|_| ())
        .map_err(Into::into);
    ioError(env, closed, format!("unable to close {path}"))
}

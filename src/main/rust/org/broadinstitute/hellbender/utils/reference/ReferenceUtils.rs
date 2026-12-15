//! Decode the master sequence dictionary with the release HTSJDK text-header API.
#![allow(non_snake_case)]
use crate::reference_types::{dictionary, hts_path, pending, text, Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};
pub(crate) fn loadFastaDictionary<'j>(env: &mut JNIEnv<'j>, raw: &str) -> HtsResult<JObject<'j>> {
    let path = hts_path(env, raw)?;
    let input = dictionaryStream(env, &path)?;
    decodeDictionary(env, raw, input)
}
pub(crate) fn loadFastaDictionaryFile<'j>(
    env: &mut JNIEnv<'j>,
    raw: &str,
) -> HtsResult<JObject<'j>> {
    use crate::java_stack_trace::{AtJavaSite, Site};
    const OWNER: &str = "org.broadinstitute.hellbender.utils.reference.ReferenceUtils";
    let path = crate::gatk_path::parse(env, "sequence-dictionary", raw, None)?;
    let input = dictionaryStream(env, &path)
        .at(
            env,
            Site::new(OWNER, "loadFastaDictionary", "ReferenceUtils.java", 78),
        )?;
    decodeDictionary(env, raw, input)
}
fn dictionaryStream<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<JObject<'j>> {
    use crate::java_stack_trace::{AtJavaSite, Site};
    const OWNER: &str = "org.broadinstitute.hellbender.utils.reference.ReferenceUtils";
    let input = env
        .call_method(path, "getInputStream", "()Ljava/io/InputStream;", &[])
        .map_err(|e| {
            Site::new(
                "org.broadinstitute.hellbender.engine.GATKPath",
                "getInputStream",
                "GATKPath.java",
                98,
            )
            .callback_error(env, e)
        })
        .at(
            env,
            Site::new(OWNER, "loadFastaDictionary", "ReferenceUtils.java", 57),
        )?
        .l()?;
    Ok(input)
}
fn decodeDictionary<'j>(
    env: &mut JNIEnv<'j>,
    raw: &str,
    input: JObject<'j>,
) -> HtsResult<JObject<'j>> {
    let result=(||->HtsResult<_>{
        let source=text(env,&input,"toString")?;let source=env.new_string(source)?;
        let lines=env.new_object("htsjdk/samtools/util/BufferedLineReader","(Ljava/io/InputStream;)V",&[(&input).into()])?;
        let codec=env.new_object("htsjdk/samtools/SAMTextHeaderCodec","()V",&[])?;
        let header=env.call_method(codec,"decode","(Lhtsjdk/samtools/util/LineReader;Ljava/lang/String;)Lhtsjdk/samtools/SAMFileHeader;",&[(&lines).into(),(&source).into()])?.l()?;
        let dict=dictionary(env,&header)?;
        if env.call_method(&dict,"isEmpty","()Z",&[])?.z()?{return Err(Failure(2,format!("Unknown file is malformed: Could not read sequence dictionary from given fasta file {raw}")));}
        Ok(dict)
    })().map_err(|e|pending(env,e));
    let close = env
        .call_method(input, "close", "()V", &[])
        .map_err(|e| pending(env, Failure(2, e.to_string())));
    let output = result?;
    close?;
    Ok(output)
}

/// Calculate the release MD5 of a closed interval using the unnormalized bytes.
/// HTSJDK uppercases ASCII while preserving IUPAC codes; the JDK supplies MD5.
pub(crate) fn calculateMD5(
    env: &mut JNIEnv,
    referencePath: &JObject,
    interval: &crate::simple_interval::SimpleInterval,
) -> HtsResult<String> {
    use jni::objects::{JByteArray, JString};
    let algo = env.new_string("MD5")?;
    let digest = env
        .call_static_method(
            "java/security/MessageDigest",
            "getInstance",
            "(Ljava/lang/String;)Ljava/security/MessageDigest;",
            &[(&algo).into()],
        )?
        .l()?;
    let path = crate::gatk_path::toPath(env, referencePath)?;
    crate::reference_file_source::with_reference_path(env, &path, |env, source| {
        let contig = env.new_string(interval.getContig())?;
        let mut pos = i64::from(interval.getStart());
        let stop = i64::from(interval.getEnd());
        while pos <= stop {
            let end = stop.min(pos + 1_000_000 - 1);
            env.with_local_frame(12, |env| -> HtsResult<()> {
                let result = env
                    .call_method(
                        source,
                        "getSubsequenceAt",
                        "(Ljava/lang/String;JJ)Lhtsjdk/samtools/reference/ReferenceSequence;",
                        &[(&contig).into(), pos.into(), end.into()],
                    )?
                    .l()?;
                let bases =
                    JByteArray::from(env.call_method(result, "getBases", "()[B", &[])?.l()?);
                env.call_static_method(
                    "htsjdk/samtools/util/StringUtil",
                    "toUpperCase",
                    "([B)V",
                    &[(&bases).into()],
                )?;
                env.call_method(&digest, "update", "([B)V", &[(&bases).into()])?;
                Ok(())
            })?;
            pos = end + 1;
        }
        let bytes = env.call_method(&digest, "digest", "()[B", &[])?.l()?;
        let hash = env.new_object(
            "java/math/BigInteger",
            "(I[B)V",
            &[1.into(), (&bytes).into()],
        )?;
        let hex = JString::from(
            env.call_method(hash, "toString", "(I)Ljava/lang/String;", &[16.into()])?
                .l()?,
        );
        let raw: String = env.get_string(&hex)?.into();
        Ok(format!("{raw:0>32}"))
    })
}

pub(crate) fn getRefBaseAtPosition<'j>(
    env: &mut JNIEnv<'j>,
    reference: &mut crate::cached_reference::CachingIndexedFastaSequenceFile,
    contig: &JObject,
    start: i32,
) -> HtsResult<JObject<'j>> {
    let seq = reference.getSubsequenceAt(env, contig, start.into(), start.into())?;
    Ok(env.call_method(seq, "getBases", "()[B", &[])?.l()?)
}

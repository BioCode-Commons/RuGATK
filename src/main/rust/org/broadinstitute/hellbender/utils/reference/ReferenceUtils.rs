//! Decode the master sequence dictionary with the release HTSJDK text-header API.
#![allow(non_snake_case)]
use crate::reference_types::{dictionary, hts_path, pending, text, Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};
pub(crate) fn loadFastaDictionary<'j>(env: &mut JNIEnv<'j>, raw: &str) -> HtsResult<JObject<'j>> {
    let path = hts_path(env, raw)?;
    let input = env
        .call_method(&path, "getInputStream", "()Ljava/io/InputStream;", &[])?
        .l()?;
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

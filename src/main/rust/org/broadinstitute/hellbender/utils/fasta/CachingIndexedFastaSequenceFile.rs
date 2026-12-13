//! Path checks from GATK CachingIndexedFastaSequenceFile before HTSJDK opens the reference.
use jni::{
    errors::Result,
    objects::{JObject, JString},
    JNIEnv,
};

fn exists(env: &mut JNIEnv, path: &JObject) -> Result<bool> {
    let options = env.new_object_array(0, "java/nio/file/LinkOption", JObject::null())?;
    env.call_static_method(
        "java/nio/file/Files",
        "exists",
        "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Z",
        &[path.into(), (&options).into()],
    )?
    .z()
}

fn uri(env: &mut JNIEnv, path: &JObject) -> Result<String> {
    let uri = env
        .call_method(path, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    let value = JString::from(
        env.call_method(uri, "toString", "()Ljava/lang/String;", &[])?
            .l()?,
    );
    let text: String = env.get_string(&value)?.into();
    Ok(text)
}

#[allow(non_snake_case)]
pub(crate) fn checkFastaPath(env: &mut JNIEnv, fasta: &JObject) -> Result<Option<String>> {
    if !exists(env, fasta)? {
        return Ok(Some(format!(
            "The specified fasta file ({}) does not exist.",
            uri(env, fasta)?
        )));
    }
    const FACTORY: &str = "htsjdk/samtools/reference/ReferenceSequenceFileFactory";
    const GET_PATH: &str = "(Ljava/nio/file/Path;)Ljava/nio/file/Path;";
    // GATK computes both names before checking for the two required files.
    let index = env
        .call_static_method(FACTORY, "getFastaIndexFileName", GET_PATH, &[fasta.into()])?
        .l()?;
    let dict = env
        .call_static_method(
            FACTORY,
            "getDefaultDictionaryForReferenceSequence",
            GET_PATH,
            &[fasta.into()],
        )?
        .l()?;
    for (name, path) in [("index", &index), ("dict", &dict)] {
        if !exists(env, path)? {
            return Ok(Some(format!("Fasta {name} file {} for reference {} does not exist. Please see https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format for help creating it.",uri(env,path)?,uri(env,fasta)?)));
        }
    }
    let gzi = env
        .call_static_method(
            "htsjdk/samtools/util/GZIIndex",
            "resolveIndexNameForBgzipFile",
            GET_PATH,
            &[fasta.into()],
        )?
        .l()?;
    if env
        .call_static_method(
            "htsjdk/samtools/util/IOUtil",
            "isBlockCompressed",
            "(Ljava/nio/file/Path;Z)Z",
            &[fasta.into(), true.into()],
        )?
        .z()?
        && !exists(env, &gzi)?
    {
        return Ok(Some(format!("Fasta bgzip index file {} for reference {} does not exist. A gzi index can be created using bgzip.",uri(env,&gzi)?,uri(env,fasta)?)));
    }
    Ok(None)
}

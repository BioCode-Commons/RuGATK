//! Open the original HTSJDK indexed FASTA reader used by ReferenceFileSource.
use crate::{
    cached_reference::checkFastaPath,
    reference_types::{hts_path, nio, pending, Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};

pub(crate) fn with_reference<'j, T>(
    env: &mut JNIEnv<'j>,
    raw: &str,
    use_reader: impl FnOnce(&mut JNIEnv<'j>, &JObject<'j>) -> HtsResult<T>,
) -> HtsResult<T> {
    let hts = hts_path(env, raw)?;
    let path = nio(env, &hts)?;
    with_reference_path(env, &path, use_reader)
}

pub(crate) fn with_reference_path<'j, T>(
    env: &mut JNIEnv<'j>,
    path: &JObject<'j>,
    use_reader: impl FnOnce(&mut JNIEnv<'j>, &JObject<'j>) -> HtsResult<T>,
) -> HtsResult<T> {
    if let Some(reason) = checkFastaPath(env, path)? {
        return Err(Failure(2, reason));
    }
    let reader = env
        .call_static_method(
            "htsjdk/samtools/reference/ReferenceSequenceFileFactory",
            "getReferenceSequenceFile",
            "(Ljava/nio/file/Path;ZZ)Lhtsjdk/samtools/reference/ReferenceSequenceFile;",
            &[path.into(), true.into(), true.into()],
        )?
        .l()?;
    let result = (|| {
        if !env.call_method(&reader, "isIndexed", "()Z", &[])?.z()? {
            return Err(Failure(3, "Expected indexed FASTA".into()));
        }
        use_reader(env, &reader)
    })()
    .map_err(|e| pending(env, e));
    let closed = env
        .call_method(&reader, "close", "()V", &[])
        .map_err(|e| pending(env, e.into()));
    let value = result?;
    closed?;
    Ok(value)
}

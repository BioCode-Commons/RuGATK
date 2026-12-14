//! Open the original HTSJDK indexed FASTA reader used by ReferenceFileSource.
use crate::{
    cached_reference::CachingIndexedFastaSequenceFile,
    reference_types::{hts_path, nio, pending, HtsResult},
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
    with_cache(env, path, |env, cache| {
        let reader = env.new_local_ref(cache.backing())?;
        use_reader(env, &reader)
    })
}

pub(crate) fn with_cached_reference<'j, T>(
    env: &mut JNIEnv<'j>,
    raw: &str,
    use_reader: impl FnOnce(&mut JNIEnv<'j>, &mut CachingIndexedFastaSequenceFile) -> HtsResult<T>,
) -> HtsResult<T> {
    let path = hts_path(env, raw)?;
    let path = nio(env, &path)?;
    with_cache(env, &path, use_reader)
}
pub(crate) fn with_cache<'j, T>(
    env: &mut JNIEnv<'j>,
    path: &JObject,
    use_reader: impl FnOnce(&mut JNIEnv<'j>, &mut CachingIndexedFastaSequenceFile) -> HtsResult<T>,
) -> HtsResult<T> {
    let mut reader = CachingIndexedFastaSequenceFile::new(env, path)?;
    let result = use_reader(env, &mut reader).map_err(|e| pending(env, e));
    let closed = reader.close(env).map_err(|e| pending(env, e.into()));
    let value = result?;
    closed?;
    Ok(value)
}

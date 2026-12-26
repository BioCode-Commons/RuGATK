//! Trinucleotide context and state dimensions.
use crate::artifact_state::ArtifactState;
pub const REF_CONTEXT_PADDING: i32 = 1;
pub const MIDDLE_INDEX: usize = REF_CONTEXT_PADDING as usize;
pub const REFERENCE_CONTEXT_SIZE: usize = MIDDLE_INDEX * 2 + 1;
pub const NUM_STATES: usize = ArtifactState::getStates().len();
pub const NUM_KMERS: usize = 4usize.pow(REFERENCE_CONTEXT_SIZE as u32);

#[cfg(feature="htsjdk-jni")]
use crate::{artifact_prior::reverseComplement, reference_types::HtsResult};
#[cfg(feature="htsjdk-jni")]
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
pub const DEFAULT_MAX_DEPTH: i32 = 200;
pub const FIELD_SEPARATOR: &str = "_";
pub const BIN_NAME: &str = "depth";

#[allow(non_snake_case)]
#[cfg(feature="htsjdk-jni")]
pub fn allKmers(env: &mut JNIEnv) -> HtsResult<Vec<String>> {
    static ALL_KMERS: std::sync::OnceLock<Vec<String>> = std::sync::OnceLock::new();
    if let Some(keys) = ALL_KMERS.get() {
        return Ok(keys.clone());
    }
    let kmers = env
        .call_static_method(
            "htsjdk/samtools/util/SequenceUtil",
            "generateAllKmers",
            "(I)Ljava/util/List;",
            &[(REFERENCE_CONTEXT_SIZE as i32).into()],
        )?
        .l()?;
    let kmers = env.auto_local(kmers);
    let computed = (0..NUM_KMERS)
        .map(|i| {
            env.with_local_frame(4, |env| {
                let item = env
                    .call_method(
                        &*kmers,
                        "get",
                        "(I)Ljava/lang/Object;",
                        &[(i as i32).into()],
                    )?
                    .l()?;
                let s = JString::from(env.new_object(
                    "java/lang/String",
                    "([B)V",
                    &[(&item).into()],
                )?);
                let kmer: String = env.get_string(&s)?.into();
                Ok(kmer)
            })
        })
        .collect::<HtsResult<Vec<_>>>()?;
    Ok(ALL_KMERS.get_or_init(|| computed).clone())
}
#[cfg(feature="htsjdk-jni")]
pub(crate) fn precedes(env: &mut JNIEnv, left: &str, right: &str) -> HtsResult<bool> {
    env.with_local_frame(4, |env| {
        let key = env.new_string(left)?;
        let other = env.new_string(right)?;
        Ok(env
            .call_method(
                &key,
                "compareTo",
                "(Ljava/lang/String;)I",
                &[(&other).into()],
            )?
            .i()?
            < 0)
    })
}
#[allow(non_snake_case)]
#[cfg(feature="htsjdk-jni")]
pub fn canonicalKmers(env: &mut JNIEnv) -> HtsResult<&'static [String]> {
    static CANONICAL_KMERS: std::sync::OnceLock<Vec<String>> = std::sync::OnceLock::new();
    if let Some(keys) = CANONICAL_KMERS.get() {
        return Ok(keys);
    }
    let mut contexts = Vec::with_capacity(NUM_KMERS / 2);
    for k in allKmers(env)? {
        let other = env.with_local_frame(6, |env| reverseComplement(env, &k))?;
        let canonical = if precedes(env, &k, &other)? { k } else { other };
        if !contexts.contains(&canonical) {
            contexts.push(canonical)
        }
    }
    Ok(CANONICAL_KMERS.get_or_init(|| contexts))
}
#[allow(non_snake_case)]
#[cfg(feature="htsjdk-jni")]
pub(crate) fn isCanonical(env: &mut JNIEnv, k: &str) -> HtsResult<bool> {
    // The release uses the same list of canonical contexts for every sample.
    Ok(canonicalKmers(env)?.iter().any(|candidate| candidate == k))
}
#[allow(non_snake_case)]
#[cfg(feature="htsjdk-jni")]
pub(crate) fn getEmptyBins<'j>(
    env: &mut JNIEnv<'j>,
    maxDepth: i32,
) -> HtsResult<jni::objects::JObjectArray<'j>> {
    let bins = env.new_object_array(maxDepth.max(0), "java/lang/Integer", JObject::null())?;
    for i in 0..maxDepth {
        let key = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[(i + 1).into()],
            )?
            .l()?;
        let key = env.auto_local(key);
        env.set_object_array_element(&bins, i, &*key)?;
    }
    Ok(bins)
}

//! Count reads with zero mapping quality across all samples. The read-backed
//! entry and the JVM overlay share the zero predicate, key and format.
#![allow(non_snake_case)]
pub fn annotate(is_variant: bool, has_likelihoods: bool) -> bool {
    is_variant && has_likelihoods
}

fn accepts_read(mapping_quality: i32) -> bool {
    mapping_quality == 0
}

/// Every Java int has one of these three signs. The zero predicate is
/// constant within each class, so one native evaluation per sign suffices.
/// A primitive bit test then consumes each virtual getter's actual result.
pub fn accepted_signs() -> i32 {
    [-1, 0, 1]
        .into_iter()
        .enumerate()
        .fold(0, |mask, (index, value)| {
            mask | (i32::from(accepts_read(value)) << index)
        })
}

/// Install the key as an interned JVM constant. JDK singletonList must still
/// create a new list for each public getKeyNames call.
pub fn getKeyNames() -> &'static str {
    "MQ0"
}

/// The public formattedValue(long) uses this format with the original
/// String.format, including the active JDK FORMAT locale.
pub fn formattedValuePattern() -> &'static str {
    "%d"
}

#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};

#[cfg(feature = "htsjdk-jni")]
fn formattedValue<'j>(
    env: &mut JNIEnv<'j>,
    mq0: i64,
) -> crate::reference_types::HtsResult<JObject<'j>> {
    let value = env
        .call_static_method(
            "java/lang/Long",
            "valueOf",
            "(J)Ljava/lang/Long;",
            &[mq0.into()],
        )?
        .l()?;
    Ok(crate::logging_utils::formatJava(env, formattedValuePattern(), &[&value])?.into())
}

/// sampleEvidence includes uninformative reads but excludes the separate
/// filtered evidence. An empty active matrix still emits a formatted zero.
#[cfg(feature = "htsjdk-jni")]
pub fn annotateWithLikelihoods<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    likelihoods: Option<&crate::per_allele_annotation::Likelihoods>,
) -> crate::reference_types::HtsResult<JObject<'j>> {
    use crate::instance_method::invoke;
    crate::utils::nonNull(vc)?;
    let variant = invoke!(env, vc, "isVariant", "()Z", &[])?.z()?;
    let Some(reads) = likelihoods.filter(|_| variant) else {
        return Ok(crate::annotation_values::empty_map(env)?);
    };
    let count = reads
        .samples
        .iter()
        .flat_map(|sample| sample.evidence)
        .filter(|read| accepts_read(read.mapping_quality))
        .count() as i64;
    env.with_local_frame_returning_local(10, |env| {
        let key = crate::annotation_values::string_key(env, getKeyNames())?;
        let value = formattedValue(env, count)?;
        Ok(env
            .call_static_method(
                "java/util/Collections",
                "singletonMap",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
                &[(&key).into(), (&value).into()],
            )?
            .l()?)
    })
}

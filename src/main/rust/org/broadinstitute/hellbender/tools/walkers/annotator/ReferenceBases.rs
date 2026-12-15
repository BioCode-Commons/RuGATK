//! Window arithmetic for the GATK 4.7.0.0 REF_BASES annotation.
//! String lengths and indices use Java UTF-16 code units.
#![allow(non_snake_case)]

const NUM_BASES_ON_EITHER_SIDE: i32 = 10;
const REFERENCE_CONTEXT_LENGTH: i32 = 2 * NUM_BASES_ON_EITHER_SIDE + 1;

/// Bounds passed to String.substring by annotate(ReferenceContext, VariantContext).
pub fn annotate(variant_start: i32, window_start: i32, bases_length: i32) -> (i32, i32) {
    let basesToDiscardInFront = variant_start
        .wrapping_sub(window_start)
        .wrapping_sub(NUM_BASES_ON_EITHER_SIDE)
        .max(0);
    let endIndex = basesToDiscardInFront
        .wrapping_add(REFERENCE_CONTEXT_LENGTH)
        .min(bases_length);
    (basesToDiscardInFront, endIndex)
}

/// Number of Ns requested from Commons Lang for a short reference window.
pub fn padding(local_bases_length: i32) -> i32 {
    REFERENCE_CONTEXT_LENGTH.wrapping_sub(local_bases_length)
}

/// The original method validates the lengths before asking for the middle substring.
pub fn getNMiddleBases(bases_length: i32, n: i32) -> (i32, i32) {
    let numBasesOnEachSide = n / 2;
    let middleIndex = bases_length / 2;
    (
        middleIndex.wrapping_sub(numBasesOnEachSide),
        middleIndex.wrapping_add(numBasesOnEachSide).wrapping_add(1),
    )
}

#[cfg(feature = "htsjdk-jni")]
pub fn annotateContext<'j>(
    env: &mut jni::JNIEnv<'j>,
    reference: &mut crate::reference_context::ReferenceContext<'_, 'j>,
    vc: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    use crate::{
        annotation_values::string_key, gatk_vcf_constants::REFERENCE_BASES_KEY,
        instance_method::invoke, reference_types::Failure,
    };
    let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
    let window=reference.getWindow().ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.getStart()\" because the return value of \"org.broadinstitute.hellbender.engine.ReferenceContext.getWindow()\" is null".into()))?.getStart();
    // Populate ReferenceContext's cached sequence in its owning local frame.
    let bases = reference.getBases(env)?;
    let bases = env.auto_local(bases);
    env.with_local_frame_returning_local(12, |env| {
        let all = env.new_object("java/lang/String", "([B)V", &[(&*bases).into()])?;
        let length = invoke!(env, &all, "length", "()I", &[])?.i()?;
        let (from, to) = annotate(start, window, length);
        let mut local = invoke!(
            env,
            &all,
            "substring",
            "(II)Ljava/lang/String;",
            &[from.into(), to.into()]
        )?
        .l()?;
        let n = padding(to - from);
        if n > 0 {
            let ns = env.new_string("N".repeat(n as usize))?;
            local = invoke!(
                env,
                &local,
                "concat",
                "(Ljava/lang/String;)Ljava/lang/String;",
                &[(&ns).into()]
            )?
            .l()?;
        }
        let key = string_key(env, REFERENCE_BASES_KEY)?;
        Ok(env
            .call_static_method(
                "java/util/Collections",
                "singletonMap",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
                &[(&key).into(), (&local).into()],
            )?
            .l()?)
    })
}

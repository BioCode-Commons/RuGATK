//! UniqueAltReadCount for the GenotypeGVCFs traversal without read likelihoods.
#![allow(non_snake_case)]

use crate::{
    annotation_utils::encodeAnyASListWithRawDelim,
    gatk_vcf_constants::AS_UNIQUE_ALT_READ_SET_COUNT_KEY,
    instance_method::invoke,
    reference_types::HtsResult,
};
use jni::{objects::JObject, JNIEnv};

pub fn annotateWithoutLikelihoods<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(8, |env| {
        let alts = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
        // The Java stream dereferences likelihoods in the per-ALT lambda.
        // An empty stream skips it and encodes an empty count list.
        if !invoke!(env, &alts, "isEmpty", "()Z", &[])?.z()? {
            use crate::java_stack_trace::{append_external, Site};
            use crate::jexl_expression_read_tag_value_filter::{collection_frames, CollectionCallback};
            let site = |method, line| Site::new(
                "org.broadinstitute.hellbender.tools.walkers.annotator.UniqueAltReadCount",
                method, "UniqueAltReadCount.java", line,
            );
            let frames = env.with_local_frame(96, |env| {
                collection_frames(env, CollectionCallback::MapToList(&alts))
            }).unwrap_or_default();
            if env.exception_check()? {
                env.exception_clear()?;
            }
            let failure = crate::numt_diagnostics::native_error(
                env, "java.lang.NullPointerException", "java/lang/NullPointerException",
                concat!("Cannot invoke \"org.broadinstitute.hellbender.utils.genotyper.",
                    "AlleleLikelihoods.bestAllelesBreakingTies()\" because \"likelihoods\" is null"),
                &[site("lambda$annotate$3", 57)],
            )?;
            for frame in frames {
                append_external(env, frame.as_obj())?;
            }
            return Err(site("annotate", 62).propagates(env, failure));
        }
        let key = env.new_string(AS_UNIQUE_ALT_READ_SET_COUNT_KEY)?;
        let value = env.new_string(encodeAnyASListWithRawDelim(&[]))?;
        Ok(env.call_static_method(
            "org/broadinstitute/hellbender/relocated/com/google/common/collect/ImmutableMap",
            "of",
            concat!("(Ljava/lang/Object;Ljava/lang/Object;)",
                    "Lorg/broadinstitute/hellbender/relocated/com/google/common/collect/ImmutableMap;"),
            &[(&key).into(), (&value).into()],
        )?.l()?)
    })
}

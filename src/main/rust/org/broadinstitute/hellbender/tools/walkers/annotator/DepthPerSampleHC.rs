//! DepthPerSampleHC.annotate with absent read likelihoods.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};
use std::sync::atomic::AtomicBool;

pub(crate) fn annotateWithoutLikelihoods(
    env: &mut JNIEnv,
    vc: &JObject,
    gt: &JObject,
    builder: &JObject,
) -> HtsResult<()> {
    static WARNED: AtomicBool = AtomicBool::new(false);
    if vc.is_null() || gt.is_null() || builder.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        ));
    }
    crate::annotation_utils::warnMissingLikelihoods(
        env,
        vc,
        "org.broadinstitute.hellbender.tools.walkers.annotator.DepthPerSampleHC",
        &WARNED,
    )
}

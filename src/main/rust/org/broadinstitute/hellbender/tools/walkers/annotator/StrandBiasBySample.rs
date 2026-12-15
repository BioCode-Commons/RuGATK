//! Preserve the existing per-sample strand table when genotyping GVCFs.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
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
    let key = env.auto_local(env.new_string("SB")?);
    if invoke!(
        env,
        gt,
        "hasExtendedAttribute",
        "(Ljava/lang/String;)Z",
        &[(&*key).into()]
    )?
    .z()?
    {
        return Ok(());
    }
    crate::annotation_utils::warnMissingLikelihoods(
        env,
        vc,
        "org.broadinstitute.hellbender.tools.walkers.annotator.StrandBiasBySample",
        &WARNED,
    )
}

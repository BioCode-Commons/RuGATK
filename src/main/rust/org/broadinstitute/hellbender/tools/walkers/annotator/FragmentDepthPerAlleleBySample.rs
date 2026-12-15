//! Fragment depth by allele in variant order.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::SampleLikelihoods,
    depth_per_allele_by_sample::{annotateWithLikelihoods, putCounts, validateInputs},
    gatk_vcf_constants::FRAGMENT_ALLELE_DEPTHS,
    instance_method::invoke,
    reference_types::HtsResult,
};
use jni::{objects::JObject, JNIEnv};

pub fn getKeyNames() -> [&'static str; 1] {
    [FRAGMENT_ALLELE_DEPTHS]
}

pub fn annotate(
    env: &mut JNIEnv,
    vc: &JObject,
    gt: &JObject,
    gb: &JObject,
    fragmentLikelihoods: Option<&SampleLikelihoods>,
) -> HtsResult<()> {
    validateInputs(vc, gb)?;
    if gt.is_null() || !invoke!(env, gt, "isCalled", "()Z", &[])?.z()? {
        return Ok(());
    }
    if let Some(lh) = fragmentLikelihoods {
        let counts = annotateWithLikelihoods(env, vc, gt, lh)?;
        env.with_local_frame(6, |env| putCounts(env, gb, FRAGMENT_ALLELE_DEPTHS, &counts))?;
    }
    Ok(())
}

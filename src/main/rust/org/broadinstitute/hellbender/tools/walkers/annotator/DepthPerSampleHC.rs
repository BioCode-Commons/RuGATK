//! Informative sample depth from the VC allele subset.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::{bestAllelesBreakingTies, SampleLikelihoods},
    depth_per_allele_by_sample::subsetRows,
    instance_method::invoke,
    likelihood_matrix::LikelihoodMatrix,
    reference_types::{text, Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};
use std::sync::atomic::AtomicBool;

pub(crate) fn annotateWithoutLikelihoods(
    env: &mut JNIEnv,
    vc: &JObject,
    gt: &JObject,
    builder: &JObject,
) -> HtsResult<()> {
    annotate(env, vc, gt, builder, None)
}

pub fn annotate(
    env: &mut JNIEnv,
    vc: &JObject,
    gt: &JObject,
    builder: &JObject,
    likelihoods: Option<&SampleLikelihoods>,
) -> HtsResult<()> {
    static WARNED: AtomicBool = AtomicBool::new(false);
    if vc.is_null() || gt.is_null() || builder.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        ));
    }
    const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.annotator.DepthPerSampleHC";
    let lh = match likelihoods {
        Some(lh) if invoke!(env, gt, "isCalled", "()Z", &[])?.z()? => lh,
        _ => return crate::annotation_utils::warnMissingLikelihoods(env, vc, OWNER, &WARNED),
    };
    env.with_local_frame(24, |env| -> HtsResult<()> {
        lh.validateSample(env, gt)?;
        let width = lh.matrix.evidenceCount();
        let depth = if width == 0 {
            0
        } else {
            let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
            if !invoke!(env, lh.alleles, "containsAll", "(Ljava/util/Collection;)Z", &[(&alleles).into()])?.z()? {
                let selected = text(env, &alleles, "toString")?;
                let available = text(env, lh.alleles, "toString")?;
                return crate::logging_utils::log(env, OWNER, "warn", &format!(
                    "VC alleles {selected} not a strict subset of AlleleLikelihoods alleles {available}"
                ));
            }
            let n = invoke!(env, &alleles, "size", "()I", &[])?.i()?;
            let subset = subsetRows(env, &alleles, lh, n)?;
            let matrix = LikelihoodMatrix::new(&subset.rows, width)?;
            let best = bestAllelesBreakingTies(env, matrix, subset.reference, lh.natural_log)?;
            best.filter(|ba| ba.isInformative()).count() as i32
        };
        invoke!(env, builder, "DP", "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;", &[depth.into()])?;
        Ok(())
    })
}

pub fn getKeyNames() -> [&'static str; 1] {
    ["DP"]
}

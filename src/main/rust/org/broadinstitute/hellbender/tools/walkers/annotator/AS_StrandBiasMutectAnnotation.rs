//! Allele-specific strand counts for Mutect2 and HaplotypeCaller.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::AS_SB_TABLE_KEY,
    per_allele_annotation::{Likelihoods, Variant},
    reference_types::HtsResult,
    strand_bias_utils::computeSBAnnotation,
};

pub fn getKeyNames() -> [&'static str; 1] {
    [AS_SB_TABLE_KEY]
}

/// Read strand is fetched only for informative, retained alleles, indexed
/// by sample and evidence position in the likelihood matrix.
pub fn annotate(
    env: &mut jni::JNIEnv,
    vc: &Variant,
    likelihoods: Option<&Likelihoods>,
    is_reverse: impl FnMut(usize, usize) -> bool,
) -> HtsResult<Option<(&'static str, String)>> {
    let Some(likelihoods) = likelihoods else {
        crate::logging_utils::log(
            env,
            "org.broadinstitute.hellbender.tools.walkers.annotator.StrandBiasBySample",
            "warn",
            "Annotation will not be calculated, alleleLikelihoodMap is null",
        )?;
        return Ok(None);
    };
    let raw = computeSBAnnotation(env, vc, likelihoods, is_reverse)?;
    Ok(Some((AS_SB_TABLE_KEY, raw)))
}

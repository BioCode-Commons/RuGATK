//! The likelihood overload is invoked only for informative best alleles.
#![allow(non_snake_case)]
use crate::allele_likelihoods_native::BestAllele;

pub const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::LIKELIHOOD_RANK_SUM_KEY]
}

pub(crate) fn getElementForRead(best: &BestAllele) -> f64 {
    debug_assert!(best.isInformative());
    best.likelihood
}

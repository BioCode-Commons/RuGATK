//! Mutect2 hard-allele filters report only alleles they evaluated.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, mutect2_allele_filter_native::Mutect2AlleleFilter,
    mutect2_filter::Mutect2Filter,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub trait HardAlleleFilter: Mutect2Filter {
    fn areAllelesArtifacts(&self, vc: &VariantContext) -> HtsResult<Vec<bool>>;
}
impl<T: HardAlleleFilter> Mutect2AlleleFilter for T {
    fn calculateErrorProbabilityForAlleles(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        Ok(self
            .areAllelesArtifacts(vc)?
            .into_iter()
            .map(|v| if v { 1. } else { 0. })
            .collect())
    }
}

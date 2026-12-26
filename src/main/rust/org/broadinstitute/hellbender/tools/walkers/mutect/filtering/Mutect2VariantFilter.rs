//! Site filters report one probability duplicated across all alternate alleles.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, mutect2_filter::Mutect2Filter,
    mutect2_filtering_engine_native::roundFinitePrecisionErrors,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub trait Mutect2VariantFilter: Mutect2Filter {
    fn calculateErrorProbability(&self, vc: &VariantContext) -> HtsResult<f64>;
}
pub fn errorProbabilities(
    filter: &impl Mutect2VariantFilter,
    vc: &VariantContext,
) -> HtsResult<Vec<f64>> {
    let p = if filter
        .requiredInfoAnnotations()
        .iter()
        .all(|key| vc.hasAttribute(key))
    {
        filter.calculateErrorProbability(vc)?
    } else {
        0.
    };
    Ok(vec![
        roundFinitePrecisionErrors(p);
        vc.getAlternateAlleles().len()
    ])
}

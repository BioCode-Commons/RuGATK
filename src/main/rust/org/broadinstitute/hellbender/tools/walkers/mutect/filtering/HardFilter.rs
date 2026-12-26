//! Mutect2 site hard filters have posterior probability zero or one.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, mutect2_filter::Mutect2Filter, mutect2_variant_filter::Mutect2VariantFilter,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub trait HardFilter: Mutect2Filter {
    fn isArtifact(&self, vc: &VariantContext) -> HtsResult<bool>;
}
impl<T: HardFilter> Mutect2VariantFilter for T {
    fn calculateErrorProbability(&self, vc: &VariantContext) -> HtsResult<f64> {
        Ok(if self.isArtifact(vc)? { 1. } else { 0. })
    }
}

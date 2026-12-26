//! PanelOfNormalsFilter for a VCF record, without read or reference queries.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_vcf_constants as keys, hard_filter::HardFilter,
    mutect2_filter::Mutect2Filter, mutect2_variant_filter, mutect_error_type::ErrorType,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
#[derive(Debug, Clone, Copy)]
pub struct PanelOfNormalsFilter;

impl Mutect2Filter for PanelOfNormalsFilter {
    fn isVariantFilter(&self) -> bool {
        true
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::ARTIFACT
    }
    fn filterName(&self) -> &'static str {
        keys::PON_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        None
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        mutect2_variant_filter::errorProbabilities(self, vc)
    }
}
impl HardFilter for PanelOfNormalsFilter {
    fn isArtifact(&self, vc: &VariantContext) -> HtsResult<bool> {
        Ok(vc.hasAttribute(keys::IN_PON_KEY))
    }
}

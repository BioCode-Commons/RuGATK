//! DuplicatedAltReadFilter for a VCF record, without read or reference queries.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_vcf_constants as keys, hard_allele_filter::HardAlleleFilter,
    mutect2_allele_filter_native, mutect2_filter::Mutect2Filter, mutect_error_type::ErrorType,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
#[derive(Debug, Clone, Copy)]
pub struct DuplicatedAltReadFilter {
    uniqueAltReadCount: i32,
}
impl DuplicatedAltReadFilter {
    pub fn new(uniqueAltReadCount: i32) -> Self {
        Self { uniqueAltReadCount }
    }
}
impl Mutect2Filter for DuplicatedAltReadFilter {
    fn isVariantFilter(&self) -> bool {
        false
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::ARTIFACT
    }
    fn filterName(&self) -> &'static str {
        keys::DUPLICATED_EVIDENCE_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        None
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[keys::AS_UNIQUE_ALT_READ_SET_COUNT_KEY]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        mutect2_allele_filter_native::errorProbabilities(self, vc)
    }
}
impl HardAlleleFilter for DuplicatedAltReadFilter {
    fn areAllelesArtifacts(&self, vc: &VariantContext) -> HtsResult<Vec<bool>> {
        let counts = vc
            .getAttributeAsIntList(keys::AS_UNIQUE_ALT_READ_SET_COUNT_KEY, 1)
            .map_err(|e| crate::queryname_sam::exception("java.lang.NumberFormatException", e))?;
        Ok(counts
            .into_iter()
            .map(|n| n.unwrap_or(1) <= self.uniqueAltReadCount)
            .collect())
    }
}

//! StrictStrandBiasFilter for a VCF record, without read or reference queries.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_vcf_constants as keys, hard_allele_filter::HardAlleleFilter,
    mutect2_allele_filter_native, mutect2_filter::Mutect2Filter, mutect_error_type::ErrorType,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
#[derive(Debug, Clone, Copy)]
pub struct StrictStrandBiasFilter {
    minReadsOnEachStrand: i32,
}
impl StrictStrandBiasFilter {
    pub fn new(minReadsOnEachStrand: i32) -> Self {
        Self {
            minReadsOnEachStrand,
        }
    }
}
impl Mutect2Filter for StrictStrandBiasFilter {
    fn isVariantFilter(&self) -> bool {
        false
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::ARTIFACT
    }
    fn filterName(&self) -> &'static str {
        keys::STRICT_STRAND_BIAS_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        None
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[keys::AS_SB_TABLE_KEY]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        mutect2_allele_filter_native::errorProbabilities(self, vc)
    }
}
impl HardAlleleFilter for StrictStrandBiasFilter {
    fn areAllelesArtifacts(&self, vc: &VariantContext) -> HtsResult<Vec<bool>> {
        // Parse before the disabled check, as the Java method still reports
        // malformed counts at a threshold of zero.
        let sbs = crate::strand_bias_utils_native::getSBsForAlleles(vc)?;
        if self.minReadsOnEachStrand == 0 || sbs.len() <= 1 {
            return Ok(Vec::new());
        }
        // The configured count is an on/off switch. Nonzero thresholds always
        // reject an allele with zero observations on either strand.
        let alleles = vc.getAlleles();
        Ok(sbs
            .iter()
            .enumerate()
            .skip(1)
            .filter(|(i, _)| !alleles.get(*i).is_some_and(|a| a.isSymbolic()))
            .map(|(_, v)| v.contains(&0))
            .collect())
    }
}

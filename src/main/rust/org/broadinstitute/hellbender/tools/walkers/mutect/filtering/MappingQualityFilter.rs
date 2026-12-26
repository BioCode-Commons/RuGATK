//! MappingQualityFilter for a VCF record, without read or reference queries.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_vcf_constants as keys, hard_allele_filter::HardAlleleFilter,
    mutect2_allele_filter_native, mutect2_filter::Mutect2Filter, mutect_error_type::ErrorType,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
#[derive(Debug, Clone, Copy)]
pub struct MappingQualityFilter {
    minMedianMappingQuality: f64,
    longIndelSize: i32,
}
impl MappingQualityFilter {
    pub fn new(minMedianMappingQuality: f64, longIndelSize: i32) -> Self {
        Self {
            minMedianMappingQuality,
            longIndelSize,
        }
    }
}
impl Mutect2Filter for MappingQualityFilter {
    fn isVariantFilter(&self) -> bool {
        false
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::ARTIFACT
    }
    fn filterName(&self) -> &'static str {
        keys::MEDIAN_MAPPING_QUALITY_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        None
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[keys::MEDIAN_MAPPING_QUALITY_KEY]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        mutect2_allele_filter_native::errorProbabilities(self, vc)
    }
}
impl HardAlleleFilter for MappingQualityFilter {
    fn areAllelesArtifacts(&self, vc: &VariantContext) -> HtsResult<Vec<bool>> {
        let indelLengths = vc.getIndelLengths();
        let values = vc
            .getAttributeAsIntList(keys::MEDIAN_MAPPING_QUALITY_KEY, 0)
            .map_err(|e| crate::queryname_sam::exception("java.lang.NumberFormatException", e))?;
        let (reference, alts) = values.split_first().ok_or_else(|| {
            crate::queryname_sam::exception(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        let mut artifacts = Vec::with_capacity(alts.len());
        for (i, alt) in alts.iter().enumerate() {
            // The Java comparison uses the signed indel length.
            let proxy = if let Some(lengths) = &indelLengths {
                *lengths.get(i).ok_or_else(|| {
                    crate::queryname_sam::exception(
                        "java.lang.IndexOutOfBoundsException",
                        format!("Index {i} out of bounds for length {}", lengths.len()),
                    )
                })? >= self.longIndelSize
            } else {
                false
            };
            let qual = if proxy { reference } else { alt };
            artifacts.push(f64::from(qual.unwrap_or(0)) < self.minMedianMappingQuality);
        }
        Ok(artifacts)
    }
}

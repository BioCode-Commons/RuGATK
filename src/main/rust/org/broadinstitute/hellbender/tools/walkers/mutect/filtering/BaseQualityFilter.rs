//! Predicate applied to the alternate alleles of the HTSJDK MBQ list.
#![allow(non_snake_case)]

pub fn areAllelesArtifacts(qual: i32, minMedianBaseQuality: f64) -> bool {
    f64::from(qual) < minMedianBaseQuality
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub mod native {
    use crate::{
        failure::HtsResult, gatk_vcf_constants as keys, hard_allele_filter::HardAlleleFilter,
        mutect2_allele_filter_native, mutect2_filter::Mutect2Filter, mutect_error_type::ErrorType,
        queryname_sam::exception,
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

    fn number(e: impl ToString) -> crate::failure::Failure {
        exception("java.lang.NumberFormatException", e.to_string())
    }
    #[derive(Debug, Clone, Copy)]
    pub struct BaseQualityFilter {
        minMedianBaseQuality: f64,
    }
    impl BaseQualityFilter {
        pub fn new(minMedianBaseQuality: f64) -> Self {
            Self {
                minMedianBaseQuality,
            }
        }
    }
    impl Mutect2Filter for BaseQualityFilter {
        fn isVariantFilter(&self) -> bool {
            false
        }
        fn errorType(&self) -> ErrorType {
            ErrorType::ARTIFACT
        }
        fn filterName(&self) -> &'static str {
            keys::MEDIAN_BASE_QUALITY_FILTER_NAME
        }
        fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
            None
        }
        fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
            &[keys::MEDIAN_BASE_QUALITY_KEY]
        }
        fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
            mutect2_allele_filter_native::errorProbabilities(self, vc)
        }
    }
    impl HardAlleleFilter for BaseQualityFilter {
        fn areAllelesArtifacts(&self, vc: &VariantContext) -> HtsResult<Vec<bool>> {
            let depths = vc
                .getAttributeAsIntList(keys::MEDIAN_BASE_QUALITY_KEY, 0)
                .map_err(number)?;
            Ok(depths
                .into_iter()
                .skip(1)
                .map(|d| super::areAllelesArtifacts(d.unwrap_or(0), self.minMedianBaseQuality))
                .collect())
        }
    }
}

//! Predicate applied to each allele in the HTSJDK MPOS list.
#![allow(non_snake_case)]

pub fn hasReadPosition(readPos: i32) -> bool {
    readPos > -1
}

/// The JDK stream calls this comparison only after the first unboxing passed
/// hasReadPosition. The release then unboxes the Integer again and reads the limit.
pub fn areAllelesArtifacts(readPos: i32, minMedianReadPosition: f64) -> bool {
    f64::from(readPos) < minMedianReadPosition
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
    pub struct ReadPositionFilter {
        minMedianReadPosition: f64,
    }
    impl ReadPositionFilter {
        pub fn new(minMedianReadPosition: f64) -> Self {
            Self {
                minMedianReadPosition,
            }
        }
    }
    impl Mutect2Filter for ReadPositionFilter {
        fn isVariantFilter(&self) -> bool {
            false
        }
        fn errorType(&self) -> ErrorType {
            ErrorType::ARTIFACT
        }
        fn filterName(&self) -> &'static str {
            keys::READ_POSITION_FILTER_NAME
        }
        fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
            None
        }
        fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
            &[keys::MEDIAN_READ_POSITON_KEY]
        }
        fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
            mutect2_allele_filter_native::errorProbabilities(self, vc)
        }
    }
    impl HardAlleleFilter for ReadPositionFilter {
        fn areAllelesArtifacts(&self, vc: &VariantContext) -> HtsResult<Vec<bool>> {
            let positions = vc
                .getAttributeAsIntList(keys::MEDIAN_READ_POSITON_KEY, 0)
                .map_err(number)?;
            Ok(positions
                .into_iter()
                .map(|p| p.unwrap_or(0))
                .map(|p| {
                    super::hasReadPosition(p)
                        && super::areAllelesArtifacts(p, self.minMedianReadPosition)
                })
                .collect())
        }
    }
}

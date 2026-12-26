//! FragmentLengthFilter.isArtifact after HTSJDK supplies the MFRL values.
#![allow(non_snake_case)]

pub fn isArtifact(alternate: i32, reference: i32, maxMedianFragmentLengthDifference: f64) -> bool {
    // Java int subtraction and Math.abs retain Integer.MIN_VALUE on overflow.
    f64::from(alternate.wrapping_sub(reference).wrapping_abs()) > maxMedianFragmentLengthDifference
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub mod native {
    use crate::{
        failure::HtsResult, gatk_vcf_constants as keys, hard_filter::HardFilter,
        mutect2_filter::Mutect2Filter, mutect2_variant_filter, mutect_error_type::ErrorType,
        queryname_sam::exception,
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

    fn number(e: impl ToString) -> crate::failure::Failure {
        exception("java.lang.NumberFormatException", e.to_string())
    }
    #[derive(Debug, Clone, Copy)]
    pub struct FragmentLengthFilter {
        maxMedianFragmentLengthDifference: f64,
    }
    impl FragmentLengthFilter {
        pub fn new(maxMedianFragmentLengthDifference: f64) -> Self {
            Self {
                maxMedianFragmentLengthDifference,
            }
        }
    }
    impl Mutect2Filter for FragmentLengthFilter {
        fn isVariantFilter(&self) -> bool {
            true
        }
        fn errorType(&self) -> ErrorType {
            ErrorType::ARTIFACT
        }
        fn filterName(&self) -> &'static str {
            keys::MEDIAN_FRAGMENT_LENGTH_DIFFERENCE_FILTER_NAME
        }
        fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
            None
        }
        fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
            &[keys::MEDIAN_FRAGMENT_LENGTH_KEY]
        }
        fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
            mutect2_variant_filter::errorProbabilities(self, vc)
        }
    }
    impl HardFilter for FragmentLengthFilter {
        fn isArtifact(&self, vc: &VariantContext) -> HtsResult<bool> {
            let vals = vc
                .getAttributeAsIntList(keys::MEDIAN_FRAGMENT_LENGTH_KEY, 0)
                .map_err(number)?;
            let alt = vals.get(1).ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    format!("Index 1 out of bounds for length {}", vals.len()),
                )
            })?;
            Ok(super::isArtifact(
                alt.unwrap_or(0),
                vals[0].unwrap_or(0),
                self.maxMedianFragmentLengthDifference,
            ))
        }
    }
}

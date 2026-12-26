//! Per-site ratio of N bases to alternate-allele depth in FilterMutectCalls.
#![allow(non_snake_case)]

/// MathUtils.sum(int[]) uses a long. GATK narrows that sum before subtracting
/// the reference depth, so subtraction must retain Java's 32-bit wraparound.
pub fn alternateDepth(sumOfDepths: i64, referenceDepth: i32) -> i32 {
    (sumOfDepths as i32).wrapping_sub(referenceDepth)
}

/// Called after the zero-depth short circuit, which avoids looking up NCount.
pub fn isArtifact(nCount: i32, altCount: i32, maxNRatio: f64) -> bool {
    f64::from(nCount) / f64::from(altCount) >= maxNRatio
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub mod native {
    use crate::mutect2_filtering_engine_native::Mutect2FilteringEngine as Engine;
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
    pub struct NRatioFilter<'a> {
        maxNRatio: f64,
        filteringEngine: &'a Engine,
    }
    impl<'a> NRatioFilter<'a> {
        pub fn new(maxNRatio: f64, filteringEngine: &'a Engine) -> Self {
            Self {
                maxNRatio,
                filteringEngine,
            }
        }
    }
    impl Mutect2Filter for NRatioFilter<'_> {
        fn isVariantFilter(&self) -> bool {
            true
        }
        fn errorType(&self) -> ErrorType {
            ErrorType::ARTIFACT
        }
        fn filterName(&self) -> &'static str {
            keys::N_RATIO_FILTER_NAME
        }
        fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
            None
        }
        fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
            &[keys::N_COUNT_KEY]
        }
        fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
            mutect2_variant_filter::errorProbabilities(self, vc)
        }
    }
    impl HardFilter for NRatioFilter<'_> {
        fn isArtifact(&self, vc: &VariantContext) -> HtsResult<bool> {
            let depths = self.filteringEngine.sumADsOverSamples(vc, true, true)?;
            let alt = super::alternateDepth(depths.iter().copied().map(i64::from).sum(), depths[0]);
            if alt == 0 {
                return Ok(false);
            }
            let n = vc.getAttributeAsInt(keys::N_COUNT_KEY, 0).map_err(number)?;
            Ok(super::isArtifact(n, alt, self.maxNRatio))
        }
    }
}

//! MultiallelicFilter.isArtifact on the original natural-log tumor odds.
#![allow(non_snake_case)]

const MULTIALLELIC_LOD_THRESHOLD: f64 = 5.0;

pub fn lodPasses(lod: f64) -> bool {
    lod > MULTIALLELIC_LOD_THRESHOLD
}

pub fn isArtifact(numPassingAltAlleles: i64, numAltAllelesThreshold: i32) -> bool {
    numPassingAltAlleles > i64::from(numAltAllelesThreshold)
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

    #[derive(Debug, Clone, Copy)]
    pub struct MultiallelicFilter {
        numAltAllelesThreshold: i32,
    }
    impl MultiallelicFilter {
        pub fn new(numAltAllelesThreshold: i32) -> Self {
            Self {
                numAltAllelesThreshold,
            }
        }
    }
    impl Mutect2Filter for MultiallelicFilter {
        fn isVariantFilter(&self) -> bool {
            true
        }
        fn errorType(&self) -> ErrorType {
            ErrorType::ARTIFACT
        }
        fn filterName(&self) -> &'static str {
            keys::MULTIALLELIC_FILTER_NAME
        }
        fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
            None
        }
        fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
            &[keys::TUMOR_LOG_10_ODDS_KEY]
        }
        fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
            mutect2_variant_filter::errorProbabilities(self, vc)
        }
    }
    impl HardFilter for MultiallelicFilter {
        fn isArtifact(&self, vc: &VariantContext) -> HtsResult<bool> {
            let lods = Engine::getTumorLogOdds(vc)?.ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    "Cannot read the array length because \"array\" is null",
                )
            })?;
            let count = lods.into_iter().filter(|x| super::lodPasses(*x)).count();
            Ok(super::isArtifact(count as i64, self.numAltAllelesThreshold))
        }
    }
}

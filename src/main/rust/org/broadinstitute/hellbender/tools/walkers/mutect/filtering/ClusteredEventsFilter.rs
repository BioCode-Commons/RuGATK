//! ClusteredEventsFilter.isArtifact after the release JDK stream takes the ECNTH maximum.
#![allow(non_snake_case)]

pub fn isArtifact(
    maximumHaplotypeEvents: i32,
    maxEventsInHaplotype: i32,
    regionEventCounts: i32,
    maxEventsInRegion: i32,
) -> bool {
    maximumHaplotypeEvents > maxEventsInHaplotype || regionEventCounts > maxEventsInRegion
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
    pub struct ClusteredEventsFilter {
        maxEventsInRegion: i32,
        maxEventsInHaplotype: i32,
    }
    impl ClusteredEventsFilter {
        pub fn new(maxEventsInRegion: i32, maxEventsInHaplotype: i32) -> Self {
            Self {
                maxEventsInRegion,
                maxEventsInHaplotype,
            }
        }
    }
    impl Mutect2Filter for ClusteredEventsFilter {
        fn isVariantFilter(&self) -> bool {
            true
        }
        fn errorType(&self) -> ErrorType {
            ErrorType::ARTIFACT
        }
        fn filterName(&self) -> &'static str {
            keys::CLUSTERED_EVENTS_FILTER_NAME
        }
        fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
            None
        }
        fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
            &[
                keys::EVENT_COUNT_IN_REGION_KEY,
                keys::EVENT_COUNT_IN_HAPLOTYPE_KEY,
            ]
        }
        fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
            mutect2_variant_filter::errorProbabilities(self, vc)
        }
    }
    impl HardFilter for ClusteredEventsFilter {
        fn isArtifact(&self, vc: &VariantContext) -> HtsResult<bool> {
            let counts = vc
                .getAttributeAsIntList(keys::EVENT_COUNT_IN_HAPLOTYPE_KEY, 0)
                .map_err(number)?;
            let region = vc
                .getAttributeAsInt(keys::EVENT_COUNT_IN_REGION_KEY, 0)
                .map_err(number)?;
            let maximum = counts
                .into_iter()
                .map(|n| n.unwrap_or(0))
                .max()
                .ok_or_else(|| exception("java.util.NoSuchElementException", "No value present"))?;
            Ok(super::isArtifact(
                maximum,
                self.maxEventsInHaplotype,
                region,
                self.maxEventsInRegion,
            ))
        }
    }
}

//! Per-allele minimum of the maximum observed tumor allele fraction.
#![allow(non_snake_case)]

/// The Genotype and filtering engine are virtual JVM objects. A missing AF
/// excludes the genotype without dispatching its isTumor test.
pub fn acceptsGenotype(hasAlleleFraction: bool, isTumor: bool) -> bool {
    hasAlleleFraction && isTumor
}

pub fn includesAllele(equalsReference: bool) -> bool {
    !equalsReference
}

/// The release uses the JDK's Stream.max(Double::compare), including its
/// ordering of NaN and signed zero, and supplies 1.0 for an empty Optional.
pub fn areAllelesArtifacts(maximumOrDefault: f64, minAf: f64) -> bool {
    maximumOrDefault < minAf
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub mod native {
    use crate::mutect2_filtering_engine_native::Mutect2FilteringEngine as Engine;
    use crate::{
        failure::HtsResult, gatk_vcf_constants as keys, hard_allele_filter::HardAlleleFilter,
        mutect2_allele_filter_native, mutect2_filter::Mutect2Filter, mutect_error_type::ErrorType,
        queryname_sam::exception,
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

    #[derive(Debug, Clone, Copy)]
    pub struct MinAlleleFractionFilter<'a> {
        minAf: f64,
        filteringEngine: &'a Engine,
    }
    impl<'a> MinAlleleFractionFilter<'a> {
        pub fn new(minAf: f64, filteringEngine: &'a Engine) -> Self {
            Self {
                minAf,
                filteringEngine,
            }
        }
        pub fn getAltData(
            &self,
            g: &ruhtsjdk::htsjdk::variant::variantcontext::Genotype,
        ) -> HtsResult<Vec<f64>> {
            crate::variant_context_getters_native::getAttributeAsDoubleArray(
                g,
                keys::ALLELE_FRACTION_KEY,
                1.,
            )?
            .ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    "Cannot read the array length because \"backingArray\" is null",
                )
            })
        }
    }
    impl Mutect2Filter for MinAlleleFractionFilter<'_> {
        fn isVariantFilter(&self) -> bool {
            false
        }
        fn errorType(&self) -> ErrorType {
            ErrorType::ARTIFACT
        }
        fn filterName(&self) -> &'static str {
            keys::ALLELE_FRACTION_FILTER_NAME
        }
        fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
            None
        }
        fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
            &[]
        }
        fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
            mutect2_allele_filter_native::errorProbabilities(self, vc)
        }
    }
    impl HardAlleleFilter for MinAlleleFractionFilter<'_> {
        fn areAllelesArtifacts(&self, vc: &VariantContext) -> HtsResult<Vec<bool>> {
            let groups = mutect2_allele_filter_native::getAltDataByAllele(vc, |g| {
                let key = keys::ALLELE_FRACTION_KEY;
                if !g.hasExtendedAttribute(key) || !self.filteringEngine.isTumor(g) {
                    return Ok(None);
                }
                self.getAltData(g).map(Some)
            })?;
            Ok(groups
                .into_iter()
                .zip(vc.getAlternateAlleles())
                .filter(|(_, a)| super::includesAllele(*a == vc.getReference()))
                .map(|(fractions, _)| {
                    let max = fractions
                        .into_iter()
                        .max_by(|x, y| match (x.is_nan(), y.is_nan()) {
                            (false, false) => x.total_cmp(y),
                            (a, b) => a.cmp(&b),
                        })
                        .unwrap_or(1.);
                    super::areAllelesArtifacts(max, self.minAf)
                })
                .collect())
        }
    }
}

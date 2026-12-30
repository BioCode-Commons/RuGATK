//! NormalArtifactFilter. The site calculation uses only the alternate with
//! the first maximum tumor LOD, even at multiallelic sites.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants as keys,
    mutect2_filter::Mutect2Filter,
    mutect2_filtering_engine_native::{
        posteriorProbabilityOfError, Mutect2FilteringEngine as Engine,
    },
    mutect2_variant_filter::{self, Mutect2VariantFilter},
    mutect_error_type::ErrorType,
    queryname_sam::exception,
    variant_context_getters_native::attributeValueToDoubleArray,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10 as pow10;
const MIN_NORMAL_ARTIFACT_RATIO: f64 = 0.1;
const IMPUTED_NORMAL_BASE_QUALITY: i32 = 30;
pub struct NormalArtifactFilter<'a> {
    normalPileupPValueThreshold: f64,
    engine: &'a Engine,
    model: crate::mutect2_filtering_engine_native::ModelSource<'a>,
}
impl<'a> NormalArtifactFilter<'a> {
    pub fn new(
        normalPileupPValueThreshold: f64,
        engine: &'a Engine,
        model: &'a crate::somatic_clustering_model::SomaticClusteringModel,
    ) -> Self {
        Self {
            normalPileupPValueThreshold,
            engine,
            model: crate::mutect2_filtering_engine_native::ModelSource::Borrowed(model),
        }
    }
}
impl<'a> NormalArtifactFilter<'a> {
    pub fn withLearningModel(normalPileupPValueThreshold: f64, engine: &'a Engine,
        model: &'a std::cell::RefCell<crate::somatic_clustering_model::SomaticClusteringModel>) -> Self {
        Self { normalPileupPValueThreshold, engine,
            model: crate::mutect2_filtering_engine_native::ModelSource::Learning(model) }
    }
}
impl Mutect2Filter for NormalArtifactFilter<'_> {
    fn isVariantFilter(&self) -> bool {
        true
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::ARTIFACT
    }
    fn filterName(&self) -> &'static str {
        keys::ARTIFACT_IN_NORMAL_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        None
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[
            keys::NORMAL_ARTIFACT_LOG_10_ODDS_KEY,
            keys::TUMOR_LOG_10_ODDS_KEY,
        ]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        mutect2_variant_filter::errorProbabilities(self, vc)
    }
}
fn index<T: Copy>(arr: &[T], i: usize) -> HtsResult<T> {
    arr.get(i).copied().ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", arr.len()),
        )
    })
}
impl Mutect2VariantFilter for NormalArtifactFilter<'_> {
    fn calculateErrorProbability(&self, vc: &VariantContext) -> HtsResult<f64> {
        let lods = Engine::getTumorLogOdds(vc)?.ok_or_else(|| {
            exception(
                "java.lang.IllegalArgumentException",
                "the input array cannot be null",
            )
        })?;
        if lods.is_empty() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "array may not be empty",
            ));
        }
        let mut max = 0;
        for i in 1..lods.len() {
            if lods[i] > lods[max] {
                max = i
            }
        }
        let counts = |tumor| {
            let ad = self.engine.sumADsOverSamples(vc, tumor, !tumor)?;
            Ok::<_, crate::failure::Failure>((
                ad.iter().copied().map(i64::from).sum::<i64>() as i32,
                index(&ad, max + 1)?,
            ))
        };
        let (td, ta) = counts(true)?;
        let (nd, na) = counts(false)?;
        let t = f64::from(ta) / f64::from(td);
        let n = if nd == 0 {
            0.
        } else {
            f64::from(na) / f64::from(nd)
        };
        if n < MIN_NORMAL_ARTIFACT_RATIO * t {
            return Ok(0.);
        }
        let key = keys::NORMAL_ARTIFACT_LOG_10_ODDS_KEY;
        let odds =
            attributeValueToDoubleArray(vc.getAttribute(key), key, -1.)?.ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "the input array cannot be null",
                )
            })?;
        let probability = posteriorProbabilityOfError(
            -(index(&odds, max)? * std::f64::consts::LN_10),
            self.model.getLogPriorOfVariantVersusArtifact(),
        )?;
        let q = vc
            .getCommonInfo()
            .getAttributeAsIntList(keys::MEDIAN_BASE_QUALITY_KEY, IMPUTED_NORMAL_BASE_QUALITY)
            .map_err(|e| exception("java.lang.NumberFormatException", e.to_string()))?;
        let median = q
            .first()
            .ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?
            .unwrap_or(IMPUTED_NORMAL_BASE_QUALITY);
        if median < 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("qual must be >= 0.0 but got {median}.0"),
            ));
        }
        let p = pow10(f64::from(median) / -10.);
        if nd < 0 {
            return Err(exception(
                "org.apache.commons.math3.exception.NotPositiveException",
                format!("number of trials ({nd})"),
            ));
        }
        let k = na.wrapping_sub(1);
        let cdf = if k < 0 {
            0.
        } else if k >= nd {
            1.
        } else {
            1. - commons_math::special::regularized_beta_35(p, (k + 1) as u32, (nd - k) as u32)
                .map_err(internal)?
        };
        Ok(if 1. - cdf < self.normalPileupPValueThreshold {
            1.
        } else {
            probability
        })
    }
}

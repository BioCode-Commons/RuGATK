//! Polymerase slippage probability for one-step STR contractions and expansions.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants as keys,
    mutect2_filter::Mutect2Filter,
    mutect2_filtering_engine_native::{
        posteriorProbabilityOfError, Mutect2FilteringEngine as Engine,
    },
    mutect_error_type::ErrorType,
    queryname_sam::exception,
    somatic_clustering_model::{ln, SomaticClusteringModel as Model},
    variant_walker_base_native::internal,
};
use commons_math::distribution::BinomialDistribution;
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

use crate::mutect2_variant_filter::Mutect2VariantFilter;
use commons_math::{error::MathError, special::regularized_beta_35};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

pub struct PolymeraseSlippageFilter<'a> {
    minSlippageLength: i32,
    slippageRate: f64,
    engine: &'a Engine,
    model: crate::mutect2_filtering_engine_native::ModelSource<'a>,
}
impl<'a> PolymeraseSlippageFilter<'a> {
    pub fn new(
        minSlippageLength: i32,
        slippageRate: f64,
        engine: &'a Engine,
        model: &'a Model,
    ) -> Self {
        Self {
            minSlippageLength,
            slippageRate,
            engine,
            model: crate::mutect2_filtering_engine_native::ModelSource::Borrowed(model),
        }
    }
}

impl<'a> PolymeraseSlippageFilter<'a> {
    pub fn withLearningModel(minSlippageLength: i32, slippageRate: f64,
        engine: &'a Engine, model: &'a std::cell::RefCell<Model>) -> Self {
        Self { minSlippageLength, slippageRate, engine,
            model: crate::mutect2_filtering_engine_native::ModelSource::Learning(model) }
    }
}

impl Mutect2Filter for PolymeraseSlippageFilter<'_> {
    fn isVariantFilter(&self) -> bool {
        true
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::ARTIFACT
    }
    fn filterName(&self) -> &'static str {
        keys::POLYMERASE_SLIPPAGE
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        Some(keys::POLYMERASE_SLIPPAGE_QUAL_KEY)
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[keys::REPEATS_PER_ALLELE_KEY, keys::REPEAT_UNIT_KEY]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        crate::mutect2_variant_filter::errorProbabilities(self, vc)
    }
}

impl Mutect2VariantFilter for PolymeraseSlippageFilter<'_> {
    fn calculateErrorProbability(&self, vc: &VariantContext) -> HtsResult<f64> {
        // The Java stream parses the entire array before checking its length,
        // although the event and Beta parameter tests only use RPA[0..2].
        let mut rpa = [0, 0];
        let values = vc
            .getCommonInfo()
            .getAttributeAsList(keys::REPEATS_PER_ALLELE_KEY);
        for (i, value) in values.iter().enumerate() {
            let text = value.to_string();
            let n = parseInt(&JStr::from(text.as_str())).map_err(|_| {
                exception(
                    "java.lang.NumberFormatException",
                    format!("For input string: \"{text}\""),
                )
            })?;
            if i < 2 {
                rpa[i] = n
            }
        }
        if values.len() < 2 {
            return Ok(0.);
        }
        let ru = vc
            .getAttributeAsString(keys::REPEAT_UNIT_KEY, "")
            .unwrap_or_default();
        let length = (ru.encode_utf16().count() as i32).wrapping_mul(rpa[0]);
        if length < self.minSlippageLength || rpa[0].wrapping_sub(rpa[1]).wrapping_abs() != 1 {
            return Ok(0.);
        }
        let ad = self.engine.sumADsOverSamples(vc, true, false)?;
        if ad.len() < 2 {
            return Ok(0.);
        }
        let n = ad.iter().copied().map(i64::from).sum::<i64>() as i32;
        let logSomatic = self
            .model
            .logLikelihoodGivenSomatic(n, n.wrapping_sub(ad[0]))?;
        let a = ad[1].wrapping_add(1);
        let b = ad[0].wrapping_add(1);
        let p = if a <= 0 || b <= 0 {
            f64::NAN
        } else {
            match regularized_beta_35(self.slippageRate, a as u32, b as u32) {
                Ok(p) => p,
                Err(MathError::NoConvergence) => BinomialDistribution::new(n, self.slippageRate)
                    .map_err(internal)?
                    .probability_35(ad[1]),
                Err(e) => return Err(internal(e)),
            }
        };
        posteriorProbabilityOfError(
            logSomatic - ln(p),
            self.model.getLogPriorOfSomaticVariant(vc, 0)?,
        )
    }
}

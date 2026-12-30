//! Numeric boundary shared by somatic site and allele filters.
#![allow(non_snake_case)]
/// Math.max(Math.min(probability,1.0),0.0) must turn negative zero positive.
pub fn roundFinitePrecisionErrors(probability: f64) -> f64 {
    if probability <= 0. {
        0.
    } else if probability > 1. {
        1.
    } else {
        probability
    }
}

use crate::{
    failure::HtsResult, gatk_vcf_constants as keys, queryname_sam::exception,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, VariantContext},
    vcf::VCFHeader,
};
use std::collections::HashSet;

#[path = "Mutect2FilteringEngine/output.rs"]
mod output;
pub use output::applyFiltersAndAccumulateOutputStats;

#[path = "Mutect2FilteringEngine/learning.rs"]
mod learning;
pub use learning::{FilteringPasses, ModelSource};

#[path = "Mutect2FilteringEngine/filters.rs"]
mod filters;
pub use filters::buildFiltersList;

pub const MIN_REPORTABLE_ERROR_PROBABILITY: f64 = 0.1;

/// Header-dependent part of the engine used by filters that do not learn a model.
#[derive(Debug)]
pub struct Mutect2FilteringEngine {
    normalSamples: HashSet<String>,
}
impl Mutect2FilteringEngine {
    pub fn fromHeader(header: &VCFHeader) -> Self {
        let normalSamples = header
            .getMetaDataInInputOrder()
            .iter()
            .filter(|line| line.getKey() == "normal_sample")
            .filter_map(|line| line.getValue().map(str::to_owned))
            .collect();
        Self { normalSamples }
    }
    pub fn isNormal(&self, genotype: &Genotype) -> bool {
        genotype
            .getSampleName()
            .is_some_and(|n| self.normalSamples.contains(n))
    }
    pub fn isTumor(&self, genotype: &Genotype) -> bool {
        !self.isNormal(genotype)
    }
    pub fn sumADsOverSamples(
        &self,
        vc: &VariantContext,
        includeTumor: bool,
        includeNormal: bool,
    ) -> HtsResult<Vec<i32>> {
        let n = vc.getAlleles().len();
        let mut depths = vec![0i32; n];
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if !(if self.isNormal(g) {
                includeNormal
            } else {
                includeTumor
            }) {
                continue;
            }
            let ad = g.getAD().ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    "Cannot load from int array because \"ad\" is null",
                )
            })?;
            if ad.len() < n {
                return Err(exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {} out of bounds for length {}", ad.len(), ad.len()),
                ));
            }
            for (d, &v) in depths.iter_mut().zip(ad) {
                *d = d.wrapping_add(v);
            }
        }
        Ok(depths)
    }
    pub fn getTumorLogOdds(vc: &VariantContext) -> HtsResult<Option<Vec<f64>>> {
        let key = keys::TUMOR_LOG_10_ODDS_KEY;
        let mut values = crate::variant_context_getters_native::attributeValueToDoubleArray(
            vc.getAttribute(key),
            key,
            -1.,
        )?;
        if let Some(values) = values.as_mut() {
            // MathUtils.LOG_10 = Math.log(10); the JDK constant is
            // 0x40026bb1bbb55516, identical to f64::consts::LN_10.
            for x in values {
                *x *= std::f64::consts::LN_10;
            }
        }
        Ok(values)
    }
}

pub const EPSILON: f64 = 1.0e-10;
pub fn posteriorProbabilityOfError(
    logOddsOfRealVersusError: f64,
    logPriorOfReal: f64,
) -> HtsResult<f64> {
    use crate::natural_log_utils_native::{log1mexp, normalizeFromLogToLinearSpace};
    let mut posterior = [
        logOddsOfRealVersusError + logPriorOfReal,
        log1mexp(logPriorOfReal, rupicard_jdk::java::lang::math::exp_f64),
    ];
    normalizeFromLogToLinearSpace(&mut posterior, crate::somatic_clustering_model::ln)?;
    Ok(posterior[1])
}

impl Mutect2FilteringEngine {
    pub fn weightedAverageOfTumorAFs(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        let mut totalWeight = 0.;
        let mut afs = vec![0.; vc.getAlternateAlleles().len()];
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if !self.isTumor(g) {
                continue;
            }
            let ad = g.getAD().ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "the input array cannot be null",
                )
            })?;
            let weight = ad.iter().copied().map(i64::from).sum::<i64>() as f64;
            totalWeight += weight;
            let sample = crate::variant_context_getters_native::getAttributeAsDoubleArray(
                g,
                keys::ALLELE_FRACTION_KEY,
                0.,
            )?
            .unwrap_or_else(|| vec![0.]);
            if sample.len() != afs.len() {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    "Arrays must have same length",
                ));
            }
            for (a, v) in afs.iter_mut().zip(sample) {
                *a += v * weight;
            }
        }
        let scale = 1. / totalWeight;
        for x in &mut afs {
            *x *= scale;
        }
        Ok(afs)
    }
}

//! Allele-specific contamination posterior over tumor sample depths.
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

use crate::{
    contamination_record_native, mutect2_allele_filter_native::Mutect2AlleleFilter,
    mutect2_filter::weightedMedianPosteriorProbability,
    variant_context_getters_native::attributeValueToDoubleArray,
};
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10 as pow10;
use rupicard_jdk::java::lang::{double, math};
use std::{collections::HashMap, path::PathBuf};

const EPSILON: f64 = 1e-10;
pub struct ContaminationFilter<'a> {
    contaminationBySample: HashMap<String, f64>,
    defaultContamination: f64,
    engine: &'a Engine,
    model: crate::mutect2_filtering_engine_native::ModelSource<'a>,
}
impl<'a> ContaminationFilter<'a> {
    pub fn new(
        tables: &[PathBuf],
        defaultContamination: f64,
        engine: &'a Engine,
        model: &'a Model,
    ) -> HtsResult<Self> {
        Self::withModel(tables, defaultContamination, engine,
            crate::mutect2_filtering_engine_native::ModelSource::Borrowed(model))
    }
    pub fn withLearningModel(tables: &[PathBuf], defaultContamination: f64,
        engine: &'a Engine, model: &'a std::cell::RefCell<Model>) -> HtsResult<Self> {
        Self::withModel(tables, defaultContamination, engine,
            crate::mutect2_filtering_engine_native::ModelSource::Learning(model))
    }
    fn withModel(tables: &[PathBuf], defaultContamination: f64, engine: &'a Engine,
        model: crate::mutect2_filtering_engine_native::ModelSource<'a>) -> HtsResult<Self> {
        let mut by_sample = HashMap::new();
        for path in tables {
            let (sample, value, _) = contamination_record_native::readFromFile(path)?
                .into_iter()
                .next()
                .ok_or_else(|| {
                    exception(
                        "java.lang.IndexOutOfBoundsException",
                        "Index 0 out of bounds for length 0",
                    )
                })?;
            if let Some(old) = by_sample.insert(sample.clone(), value) {
                return Err(exception(
                    "java.lang.IllegalStateException",
                    format!(
                        "Duplicate key {sample} (attempted merging values {} and {})",
                        double::toString(old),
                        double::toString(value)
                    ),
                ));
            }
        }
        Ok(Self {
            contaminationBySample: by_sample,
            defaultContamination,
            engine,
            model,
        })
    }
}

impl Mutect2Filter for ContaminationFilter<'_> {
    fn isVariantFilter(&self) -> bool {
        false
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::NON_SOMATIC
    }
    fn filterName(&self) -> &'static str {
        keys::CONTAMINATION_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        Some(keys::CONTAMINATION_QUAL_KEY)
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[keys::POPULATION_AF_KEY]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        crate::mutect2_allele_filter_native::errorProbabilities(self, vc)
    }
}

impl Mutect2AlleleFilter for ContaminationFilter<'_> {
    fn calculateErrorProbabilityForAlleles(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        let mut pairs = vec![Vec::new(); vc.getAlternateAlleles().len()];
        let key = keys::POPULATION_AF_KEY;
        let mut afs: Option<Vec<f64>> = None;
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if !self.engine.isTumor(g) {
                continue;
            }
            let value = g
                .getSampleName()
                .and_then(|name| self.contaminationBySample.get(name))
                .copied()
                .unwrap_or(self.defaultContamination);
            let contamination = math::max_f64(0., math::min_f64(value, 1. - EPSILON));
            let ad = g.getAD().ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "the input array cannot be null",
                )
            })?;
            let n = ad.iter().copied().map(i64::from).sum::<i64>() as i32;
            let alts = ad
                .get(1..)
                .ok_or_else(|| exception("java.lang.IllegalArgumentException", "1 > 0"))?;
            // POW10 and the POPAF values are identical for every sample.
            // Parse on the first tumor only, after its AD has been read.
            if afs.is_none() {
                let pop = attributeValueToDoubleArray(vc.getAttribute(key), key, f64::INFINITY)?
                    .unwrap_or_else(|| vec![f64::INFINITY; 2]);
                afs = Some(pop.into_iter().map(|p| pow10(-p)).collect());
            }
            let afs = afs.as_deref().unwrap_or_default();
            let mut logOdds = alts
                .iter()
                .map(|&k| self.model.logLikelihoodGivenSomatic(n, k))
                .collect::<HtsResult<Vec<_>>>()?;
            for (i, &f) in afs.iter().enumerate() {
                let k = *alts.get(i).ok_or_else(|| {
                    exception(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {i} out of bounds for length {}", alts.len()),
                    )
                })?;
                let binomial = |p| {
                    BinomialDistribution::new(n, p)
                        .map(|b| b.probability_35(k))
                        .map_err(internal)
                };
                let single = 2. * f * (1. - f) * binomial(contamination / 2.)?
                    + (f * f) * binomial(contamination)?;
                let many = binomial(contamination * f)?;
                logOdds[i] -= ln(math::max_f64(single, many));
            }
            for (i, &lod) in logOdds.iter().take(afs.len()).enumerate() {
                let p = posteriorProbabilityOfError(
                    lod,
                    self.model.getLogPriorOfSomaticVariant(vc, i)?,
                )?;
                pairs[i].push((alts[i], p));
            }
        }
        Ok(pairs
            .iter_mut()
            .map(|v| {
                if v.is_empty() {
                    f64::NAN
                } else {
                    weightedMedianPosteriorProbability(v)
                }
            })
            .collect())
    }
}

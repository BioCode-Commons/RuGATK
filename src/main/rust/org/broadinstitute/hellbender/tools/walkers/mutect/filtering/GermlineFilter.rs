//! Site-level germline risk from somatic, population and segment evidence.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants as keys,
    mutect2_filter::Mutect2Filter,
    mutect2_filtering_engine_native::Mutect2FilteringEngine as Engine,
    mutect_error_type::ErrorType,
    queryname_sam::exception,
    somatic_clustering_model::{ln, SomaticClusteringModel as Model},
    variant_walker_base_native::internal,
};
use commons_math::distribution::BinomialDistribution;
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

use crate::{
    failure::Failure,
    minor_allele_fraction_record_native::readFromFile,
    mutect2_variant_filter::Mutect2VariantFilter,
    natural_log_utils_native::{log1mexp, logSumExpWith, normalizeFromLogToLinearSpace},
    variant_context_getters_native::attributeValueToDoubleArray,
};
use ruhtsjdk::htsjdk::samtools::util::OverlapDetector;
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10 as pow10;
use rupicard_jdk::java::lang::math::exp_f64;
use std::{collections::HashMap, path::PathBuf};

const MIN_ALLELE_FRACTION_FOR_GERMLINE_HOM_ALT: f64 = 0.9;
const EPSILON: f64 = 1e-10;

pub struct GermlineFilter<'a> {
    tumorSegments: HashMap<String, OverlapDetector<u64>>,
    engine: &'a Engine,
    model: &'a Model,
}
impl<'a> GermlineFilter<'a> {
    pub fn new(
        tumorSegmentationTables: &[PathBuf],
        engine: &'a Engine,
        model: &'a Model,
    ) -> HtsResult<Self> {
        let mut tumorSegments = HashMap::new();
        for path in tumorSegmentationTables {
            let (name, records) = readFromFile(path)?;
            let mut detector = OverlapDetector::new(0, 0);
            for r in records {
                detector
                    .addLhs(r.minorAlleleFraction.to_bits(), &r.interval)
                    .map_err(internal)?;
            }
            if let Some(name) = name {
                if tumorSegments.insert(name.clone(), detector).is_some() {
                    return Err(exception(
                        "java.lang.IllegalStateException",
                        format!("Duplicate key {name}"),
                    ));
                }
            }
        }
        Ok(Self {
            tumorSegments,
            engine,
            model,
        })
    }
    fn computeMinorAlleleFraction(
        &self,
        vc: &VariantContext,
        alleleCounts: &[i32],
    ) -> HtsResult<f64> {
        let mut sum = 0.;
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if !self.engine.isTumor(g) {
                continue;
            }
            let mut maf = 0.5;
            if let Some(detector) = g.getSampleName().and_then(|k| self.tumorSegments.get(k)) {
                let hits = detector.getOverlaps(vc);
                if hits.len() > 1 {
                    // The original chooses an arbitrary HashSet element. There
                    // is no stable priority between different overlapping MAFs.
                    return Err(Failure(
                        69,
                        "Multiple overlapping tumor segments with different allele fractions"
                            .into(),
                    ));
                }
                if let Some(&bits) = hits.iter().next() {
                    maf = f64::from_bits(bits)
                }
            }
            let depths = g.getAD().ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "the input array cannot be null",
                )
            })?;
            sum += maf * (depths.iter().copied().map(i64::from).sum::<i64>() as f64);
        }
        Ok(sum / (alleleCounts.iter().copied().map(i64::from).sum::<i64>() as f64))
    }
    pub fn germlineProbability(
        normalLogOdds: f64,
        hetOdds: f64,
        homAltOdds: f64,
        populationAF: f64,
        logPriorSomatic: f64,
    ) -> HtsResult<f64> {
        let p = populationAF;
        let nonSomatic = log1mexp(logPriorSomatic, exp_f64);
        let het = ln(2. * p * (1. - p)) + hetOdds + normalLogOdds + nonSomatic;
        let hom = ln(p * p) + homAltOdds + normalLogOdds + nonSomatic;
        let germline = logSumExpWith(&[het, hom], ln)?;
        let somatic = ln((1. - p) * (1. - p)) + logPriorSomatic;
        let mut post = [germline, somatic];
        normalizeFromLogToLinearSpace(&mut post, ln)?;
        Ok(post[0])
    }
}

impl Mutect2Filter for GermlineFilter<'_> {
    fn isVariantFilter(&self) -> bool {
        true
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::NON_SOMATIC
    }
    fn filterName(&self) -> &'static str {
        keys::GERMLINE_RISK_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        Some(keys::GERMLINE_QUAL_KEY)
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[keys::TUMOR_LOG_10_ODDS_KEY, keys::POPULATION_AF_KEY]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        crate::mutect2_variant_filter::errorProbabilities(self, vc)
    }
}

fn index<T: Copy>(values: &[T], i: usize) -> HtsResult<T> {
    values.get(i).copied().ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", values.len()),
        )
    })
}
impl Mutect2VariantFilter for GermlineFilter<'_> {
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
        let get = |k: &str| attributeValueToDoubleArray(vc.getAttribute(k), k, -1.);
        let normal = if vc.hasAttribute(keys::NORMAL_LOG_10_ODDS_KEY) {
            get(keys::NORMAL_LOG_10_ODDS_KEY)?
        } else {
            None
        };
        let pop = get(keys::POPULATION_AF_KEY)?.ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                "Missing population frequencies",
            )
        })?;
        let populationAF = pow10(-index(&pop, max)?);
        if populationAF < EPSILON {
            return Ok(0.);
        }
        if populationAF > 1. - EPSILON {
            return Ok(1.);
        }
        let counts = self.engine.sumADsOverSamples(vc, true, false)?;
        let n = counts.iter().copied().map(i64::from).sum::<i64>() as i32;
        if n == 0 {
            return Ok(0.);
        }
        let alt = index(&counts, max + 1)?;
        let fraction = index(&self.engine.weightedAverageOfTumorAFs(vc)?, max)?;
        let maf = self.computeMinorAlleleFraction(vc, &counts)?;
        let logProbability = |p| {
            BinomialDistribution::new(n, p)
                .map(|b| b.log_probability_35(alt))
                .map_err(internal)
        };
        let logGermline = -std::f64::consts::LN_2
            + logSumExpWith(&[logProbability(maf)?, logProbability(1. - maf)?], ln)?;
        let hetOdds = logGermline - self.model.logLikelihoodGivenSomatic(n, alt)?;
        let homAltOdds = if fraction < MIN_ALLELE_FRACTION_FOR_GERMLINE_HOM_ALT {
            f64::NEG_INFINITY
        } else {
            0.
        };
        let normalLod = if let Some(lods) = normal {
            index(&lods, max)? * std::f64::consts::LN_10
        } else {
            0.
        };
        Self::germlineProbability(
            -normalLod,
            hetOdds,
            homAltOdds,
            populationAF,
            self.model.getLogPriorOfSomaticVariant(vc, max)?,
        )
    }
}

//! Observation and mismatch updates used by the BQSR engine.
#![allow(non_snake_case)]
const MULTIPLIER: f64 = 100000.0;

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum DatumError {
    NegativeObservations,
    NegativeMismatches,
    NegativeReportedQuality,
}

#[derive(Debug, Clone, Copy)]
pub struct RecalDatum {
    pub numObservations: i64,
    /// Original internal representation, including the scaling applied by GATK.
    pub numMismatches: f64,
    pub reportedQuality: f64,
    pub empiricalQuality: i32,
}

impl RecalDatum {
    #[cfg(feature = "jvm-free")]
    pub(crate) fn stringForCSV(&mut self) -> String {
        use crate::annotation_utils_native::formatTwoDecimals;
        let empirical = self.getEmpiricalQuality(self.reportedQuality);
        format!(
            "{},{},{},{},{}",
            self.numObservations,
            formatTwoDecimals(self.getNumMismatches()),
            formatTwoDecimals(empirical),
            formatTwoDecimals(self.reportedQuality),
            formatTwoDecimals(empirical - self.reportedQuality)
        )
    }

    pub fn new(
        numObservations: i64,
        numMismatches: f64,
        reportedQuality: i8,
    ) -> Result<Self, DatumError> {
        if numObservations < 0 {
            return Err(DatumError::NegativeObservations);
        }
        if numMismatches < 0.0 {
            return Err(DatumError::NegativeMismatches);
        }
        if reportedQuality < 0 {
            return Err(DatumError::NegativeReportedQuality);
        }
        Ok(Self {
            numObservations,
            numMismatches: numMismatches * MULTIPLIER,
            reportedQuality: f64::from(reportedQuality),
            empiricalQuality: -1,
        })
    }

    pub fn increment(&mut self, observations: i64, mismatches: f64) {
        self.numObservations = self.numObservations.wrapping_add(observations);
        self.numMismatches += mismatches * MULTIPLIER;
        self.empiricalQuality = -1;
    }
}

/// Read the original cached quality before requesting its calculation with the supplied prior.
pub fn getEmpiricalQuality<E>(
    empiricalQuality: i32,
    priorQualityScore: f64,
    calculate: impl FnOnce(f64) -> Result<i32, E>,
) -> Result<f64, E> {
    let quality = if empiricalQuality == -1 {
        calculate(priorQualityScore)?
    } else {
        empiricalQuality
    };
    Ok(f64::from(quality))
}

#[cfg(feature = "jvm-free")]
impl RecalDatum {
    pub(crate) fn getNumMismatches(&self) -> f64 {
        self.numMismatches / MULTIPLIER
    }
    pub(crate) fn setNumMismatches(&mut self, errors: f64) -> Result<(), DatumError> {
        if errors < 0.0 {
            return Err(DatumError::NegativeMismatches);
        }
        self.numMismatches = errors * MULTIPLIER;
        self.empiricalQuality = -1;
        Ok(())
    }
    fn calcExpectedErrors(&self) -> f64 {
        use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
        let q = self.reportedQuality;
        let p = if (0.0..=93.0).contains(&q) && q.fract() == 0.0 {
            crate::quality_utils_bqsr::ERROR_PROB[q as usize]
        } else {
            probability_pow10(q / -10.0)
        };
        self.numObservations as f64 * p
    }
    pub(crate) fn combine(&mut self, other: &Self) {
        let expected = self.calcExpectedErrors() + other.calcExpectedErrors();
        self.increment(other.numObservations, other.getNumMismatches());
        self.reportedQuality =
            -10.0 * crate::qual_quantizer::log10(expected / self.numObservations as f64);
    }
    pub(crate) fn getEmpiricalQuality(&mut self, prior: f64) -> f64 {
        if self.empiricalQuality < 0 {
            let errors = ((self.numMismatches / MULTIPLIER + 0.5) as i64).wrapping_add(1);
            let observations = self.numObservations.wrapping_add(2);
            self.empiricalQuality =
                Self::bayesianEstimateOfEmpiricalQuality(observations, errors, prior).min(93);
        }
        f64::from(self.empiricalQuality)
    }
    pub(crate) fn getLogPrior(qualityScore: usize, prior: f64) -> f64 {
        use std::sync::OnceLock;
        static LOG_PRIOR: OnceLock<[f64; 41]> = OnceLock::new();
        let cache = LOG_PRIOR.get_or_init(|| {
            let gaussian = commons_math::distribution::NormalDensity35::new(0.5)
                .expect("positive standard deviation");
            std::array::from_fn(|i| gaussian.log_density(0.0, i as f64))
        });
        let difference = ((qualityScore as f64 - prior) as i32)
            .unsigned_abs()
            .min(40);
        cache[difference as usize]
    }
    pub(crate) fn getLogBinomialLikelihood(
        qualityScore: usize,
        mut observations: i64,
        mut errors: i64,
    ) -> f64 {
        const MAX: i64 = i32::MAX as i64 - 1;
        if observations == 0 {
            return 0.0;
        }
        if observations > MAX {
            let fraction = MAX as f64 / observations as f64;
            errors = rupicard_jdk::java::lang::math::round_f64(errors as f64 * fraction);
            observations = MAX;
        }
        let probability = crate::quality_utils_bqsr::ERROR_PROB[qualityScore];
        let Ok(distribution) =
            commons_math::distribution::BinomialDistribution::new(observations as i32, probability)
        else {
            return -f64::MAX;
        };
        let value = distribution.log_probability_35(errors as i32);
        if value.is_finite() {
            value
        } else {
            -f64::MAX
        }
    }
    pub(crate) fn bayesianEstimateOfEmpiricalQuality(
        observations: i64,
        errors: i64,
        prior: f64,
    ) -> i32 {
        let mut best = 0;
        let mut score = f64::NEG_INFINITY;
        for q in 0..=crate::quality_utils_bqsr::MAX_REASONABLE_Q_SCORE {
            let posterior = Self::getLogPrior(q, prior)
                + Self::getLogBinomialLikelihood(q, observations, errors);
            if posterior > score {
                best = q;
                score = posterior;
            }
        }
        best as i32
    }
}

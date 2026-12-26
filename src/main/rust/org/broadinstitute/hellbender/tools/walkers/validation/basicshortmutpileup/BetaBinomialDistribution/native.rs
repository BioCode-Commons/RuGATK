//! Beta-binomial probability for the somatic panel likelihood.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, queryname_sam::exception, variant_walker_base_native::internal,
};
use commons_math::{combinatorics::binomial_coefficient_log, special::log_beta_35};
use rupicard_jdk::java::lang::math::exp_f64;

/// The trial count, observed successes and log coefficient are unchanged
/// throughout a fit. Each optimizer step only changes the shape parameters.
#[derive(Clone, Copy)]
pub(crate) struct Observation {
    k: i32,
    n: i32,
    coefficient: f64,
}

impl Observation {
    pub(crate) fn new(n: i32, k: i32) -> HtsResult<Self> {
        if n < 0 {
            return Err(exception("java.lang.IllegalArgumentException",
                "number of trials must be greater than (or equal to) zero."));
        }
        if k < 0 {
            return Err(exception("java.lang.IllegalArgumentException",
                "Number of successes must be greater than or equal to zero."));
        }
        let coefficient = if k > n { f64::NEG_INFINITY }
            else { binomial_coefficient_log(n, k).map_err(internal)? };
        Ok(Self { n, k, coefficient })
    }
}

pub(crate) struct BetaBinomialDistribution {
    alpha: f64,
    beta: f64,
    logBeta: f64,
}

impl BetaBinomialDistribution {
    pub(crate) fn new(alpha: f64, beta: f64) -> HtsResult<Self> {
        for (name, value) in [("alpha", alpha), ("beta", beta)] {
            if !(value > 0.) {
                return Err(exception("java.lang.IllegalArgumentException",
                    format!("{name} must be greater than zero.")));
            }
        }
        Ok(Self { alpha, beta, logBeta: log_beta_35(alpha, beta) })
    }

    pub(crate) fn logProbability(&self, x: &Observation) -> f64 {
        if x.k > x.n {
            return f64::NEG_INFINITY;
        }
        x.coefficient + log_beta_35(f64::from(x.k) + self.alpha,
            f64::from(x.n - x.k) + self.beta) - self.logBeta
    }

    pub(crate) fn probability(&self, x: &Observation) -> f64 {
        exp_f64(self.logProbability(x))
    }
}

impl BetaBinomialDistribution {
    /// GATK intentionally adds probabilities in ascending order, without
    /// normalizing the sum or clamping values a few ULP beyond one.
    pub(crate) fn cumulativeProbability(&self, n: i32, k: i32) -> HtsResult<f64> {
        if k < 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Number of successes must be greater than or equal to zero.",
            ));
        }
        let mut result = 0.;
        for i in 0..=k {
            result += self.probability(&Observation::new(n, i)?);
        }
        Ok(result)
    }
}

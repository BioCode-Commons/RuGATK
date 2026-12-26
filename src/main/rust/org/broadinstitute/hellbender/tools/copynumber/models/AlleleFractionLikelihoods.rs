//! Marginal and segment likelihoods for the copy-number allele-fraction model.
#![allow(non_snake_case)]
use crate::{
    allele_fraction_global_parameters::AlleleFractionGlobalParameters,
    allele_fraction_segmented_data::{AlleleFractionSegmentedData, IndexedAllelicCount},
    allele_fraction_state::MinorFractions,
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio_segment::doubleStreamSum,
    failure::HtsResult,
    function_cache::FunctionCache,
    natural_log_utils_native::logSumExp,
};
use commons_math::{
    combinatorics::binomial_coefficient_log,
    special::{log_gamma, natural_log},
};
use std::cell::RefCell;

const EPSILON: f64 = 1e-10;

fn atLeastEpsilon(x: f64) -> f64 {
    if x < EPSILON {
        EPSILON
    } else {
        x
    }
}
fn log(x: f64) -> f64 {
    natural_log(atLeastEpsilon(x))
}

// Preserve Double.equals for both zero signs and for all NaN payloads.
fn key(x: f64) -> u64 {
    if x.is_nan() {
        f64::NAN.to_bits()
    } else {
        x.to_bits()
    }
}
type DoubleCache = FunctionCache<u64, fn(&u64) -> f64>;
thread_local! {
    static LOG_CACHE: RefCell<DoubleCache> = RefCell::new(DoubleCache::new(|k| log(f64::from_bits(*k))));
    static LOG_GAMMA_CACHE: RefCell<DoubleCache> = RefCell::new(DoubleCache::new(|k| log_gamma(f64::from_bits(*k))));
}

pub fn hetLogLikelihood(
    parameters: &AlleleFractionGlobalParameters,
    minorFraction: f64,
    allelicCount: &IndexedAllelicCount<'_>,
) -> HtsResult<f64> {
    let alpha = parameters.getAlpha();
    let beta = parameters.getBeta();
    let pi = parameters.getOutlierProbability();
    let majorFraction = 1.0 - minorFraction;
    let (logPi, logNotPi, logBeta, logMinorFraction, logMajorFraction) =
        LOG_CACHE.with_borrow_mut(|cache| {
            (
                cache.computeIfAbsent(key(pi)),
                cache.computeIfAbsent(key((1.0 - pi) / 2.0)),
                cache.computeIfAbsent(key(beta)),
                cache.computeIfAbsent(key(minorFraction)),
                cache.computeIfAbsent(key(majorFraction)),
            )
        });
    let logcCommon = alpha * logBeta
        - LOG_GAMMA_CACHE.with_borrow_mut(|cache| cache.computeIfAbsent(key(alpha)));
    let a = allelicCount.getAltReadCount();
    let r = allelicCount.getRefReadCount();
    let n = a.wrapping_add(r);

    // The second orientation swaps the already-rounded fractions. Recomputing
    // 1 - majorFraction for the denominator changes the last bits.
    let orientation = |f, complement: f64, logF: f64, logComplement: f64| {
        let lambda0 = biasPosteriorMode(alpha, beta, f, a, r);
        let kappa = biasPosteriorCurvature(alpha, f, r, n, lambda0);
        let rho = biasPosteriorEffectiveAlpha(lambda0, kappa);
        let tau = biasPosteriorEffectiveBeta(lambda0, kappa);
        let logc = logcCommon
            + f64::from(a) * logF
            + f64::from(r) * logComplement
            + (f64::from(r) + alpha - rho) * log(lambda0)
            + (tau - beta) * lambda0
            - f64::from(n) * log(f + complement * lambda0);
        logNotPi + logc + log_gamma(rho) - rho * log(tau)
    };
    let altMinorLogLikelihood = orientation(
        minorFraction,
        majorFraction,
        logMinorFraction,
        logMajorFraction,
    );
    let refMinorLogLikelihood = orientation(
        majorFraction,
        minorFraction,
        logMajorFraction,
        logMinorFraction,
    );
    let outlierLogLikelihood = logPi
        - natural_log(f64::from(n.wrapping_add(1)))
        - binomial_coefficient_log(n, a).map_err(illegalArgument)?;
    logSumExp(&[
        altMinorLogLikelihood,
        refMinorLogLikelihood,
        outlierLogLikelihood,
    ])
}

fn sum(values: impl Iterator<Item = HtsResult<f64>>) -> HtsResult<f64> {
    let mut failure = None;
    let result = doubleStreamSum(values.map_while(|value| match value {
        Ok(x) => Some(x),
        Err(e) => {
            failure = Some(e);
            None
        }
    }));
    match failure {
        Some(e) => Err(e),
        None => Ok(result),
    }
}

pub fn segmentLogLikelihood(
    parameters: &AlleleFractionGlobalParameters,
    minorFraction: f64,
    allelicCountsInSegment: &[IndexedAllelicCount<'_>],
) -> HtsResult<f64> {
    sum(allelicCountsInSegment
        .iter()
        .map(|count| hetLogLikelihood(parameters, minorFraction, count)))
}

pub fn logLikelihood(
    parameters: &AlleleFractionGlobalParameters,
    minorFractions: &MinorFractions,
    data: &AlleleFractionSegmentedData<'_>,
) -> HtsResult<f64> {
    sum((0..data.getNumSegments()).map(|segment| {
        segmentLogLikelihood(
            parameters,
            minorFractions.0[segment],
            data.getIndexedAllelicCountsInSegment(segment),
        )
    }))
}

fn biasPosteriorMode(alpha: f64, beta: f64, f: f64, a: i32, r: i32) -> f64 {
    let w = (1.0 - f) * (f64::from(a) - alpha + 1.0) + beta * f;
    atLeastEpsilon(
        ((w * w + 4.0 * beta * f * (1.0 - f) * (f64::from(r) + alpha - 1.0)).sqrt() - w)
            / (2.0 * beta * (1.0 - f)),
    )
}

fn biasPosteriorCurvature(alpha: f64, f: f64, r: i32, n: i32, lambda0: f64) -> f64 {
    let y = (1.0 - f) / (f + (1.0 - f) * lambda0);
    f64::from(n) * y * y - (f64::from(r) + alpha - 1.0) / (lambda0 * lambda0)
}

fn biasPosteriorEffectiveAlpha(lambda0: f64, kappa: f64) -> f64 {
    atLeastEpsilon(1.0 - kappa * lambda0 * lambda0)
}

fn biasPosteriorEffectiveBeta(lambda0: f64, kappa: f64) -> f64 {
    atLeastEpsilon(-kappa * lambda0)
}

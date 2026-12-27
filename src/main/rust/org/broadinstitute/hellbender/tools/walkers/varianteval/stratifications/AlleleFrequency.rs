//! Linear allele frequency and the comparison-based logit scale used by AlleleFrequencyQC.
use super::*;
use arguments::StratifyingScale;
use rupicard_jdk::java::lang::math::{log10_with_reciprocal, round_f64};
const LOG_LIMIT: i64 = 30;
pub(super) fn states(scale: StratifyingScale) -> Vec<String> {
    if matches!(scale, StratifyingScale::Logarithmic) {
        return (-LOG_LIMIT..=LOG_LIMIT).map(|n| n.to_string()).collect();
    }
    let mut names = Vec::new();
    let mut x = 0.;
    while x <= 1.005 {
        names.push(crate::annotation_utils_native::formatThreeDecimals(x));
        x += 0.005;
    }
    names
}
fn maximum(vc: &VC) -> Option<f64> {
    vc
        .getAttributeAsDoubleList("AF", 0.0)
        .ok()?
        .into_iter()
        .flatten()
        .reduce(|a, b| {
            if a.is_nan() || b.is_nan() {
                f64::NAN
            } else {
                a.max(b)
            }
        })
}

fn getLogitBucket(alleleFrequency: f64) -> i64 {
    let logit = alleleFrequency / (1.0 - alleleFrequency);
    let log10 = log10_with_reciprocal(logit, crate::math_utils_native::reciprocalEstimate);
    // The Java code casts to Float before Math.round(float).
    let score = (-10.0 * log10) as f32;
    round_f64(f64::from(score)).clamp(-LOG_LIMIT, LOG_LIMIT)
}

pub(super) fn getRelevantStates(eval: &VC, comp: Option<&VC>, scale: StratifyingScale) -> Option<usize> {
    // Collections.max(eval.AF) is evaluated even when the comparison
    // track will supply the actual frequency. An empty list drops the site.
    let observed = maximum(eval)?;
    if matches!(scale, StratifyingScale::Logarithmic) {
        let expected = match comp {
            Some(vc) => maximum(vc)?,
            None => 0.0,
        };
        return Some((getLogitBucket(expected + 1.0e-6) + LOG_LIMIT) as usize);
    }
    let scaled = observed / 5.0;
    if !scaled.is_finite() {
        return if scaled.is_nan() { Some(0) } else { None };
    }
    let ulp = f64::from_bits(scaled.abs().to_bits() + 1) - scaled.abs();
    usize::try_from(round_f64((scaled + ulp) * 1000.0)).ok()
}

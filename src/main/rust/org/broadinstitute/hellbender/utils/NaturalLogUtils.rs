//! Natural logarithms and normalization in the original evaluation order.

use crate::genotype_math::jdk_log;

/// Compute ln(1 - exp(a)) without cancellation near zero.
pub fn log1mexp(a: f64, exp: fn(f64) -> f64) -> f64 {
    if a > 0.0 {
        return f64::NAN;
    }
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    if a < -std::f64::consts::LN_2 {
        (-exp(a)).ln_1p()
    } else {
        (-a.exp_m1()).ln()
    }
}

/// Retain the first maximum and add shifted exponentials in encounter order.
#[allow(non_snake_case)]
pub fn logSumExp(logValues: &[f64]) -> crate::failure::HtsResult<f64> {
    logSumExpWith(logValues, jdk_log)
}

#[allow(non_snake_case)]
pub(crate) fn logSumExpWith(logValues: &[f64], natural_log: fn(f64) -> f64) -> crate::failure::HtsResult<f64> {
    use rupicard_jdk::java::lang::math::exp_f64;
    let maxElementIndex = crate::math_utils::maxElementIndex(logValues)?;
    let maxValue = logValues[maxElementIndex];
    if maxValue == f64::NEG_INFINITY {
        return Ok(maxValue);
    }
    let mut sum = 1.0;
    for (i, &v) in logValues.iter().enumerate() {
        if i != maxElementIndex && v != f64::NEG_INFINITY {
            sum += exp_f64(v - maxValue);
        }
    }
    if !sum.is_finite() {
        return Err(crate::failure::Failure(
            3, "java.lang.IllegalArgumentException: logValues must be non-infinite and non-NAN".into(),
        ));
    }
    Ok(maxValue + if sum == 1.0 { 0.0 } else { natural_log(sum) })
}

#[allow(non_snake_case)]
pub fn normalizeFromLogToLinearSpace(logValues: &mut [f64], log: fn(f64)->f64) -> crate::failure::HtsResult<()> {
    let logSum = logSumExpWith(logValues, log)?;
    for value in logValues {
        *value = rupicard_jdk::java::lang::math::exp_f64(*value - logSum);
    }
    Ok(())
}

/// Two-log form. Its exponential uses FastMath instead of java.lang.Math.
#[allow(non_snake_case)]
pub fn logSumLog(a: f64, b: f64) -> f64 {
    use commons_math::special::fast_exp_35 as fast_exp;
    let (high, low) = if a > b { (a, b) } else { (b, a) };
    high + jdk_log(1.0 + fast_exp(low - high))
}

//! Arithmetic inside the five Dirichlet weight transformations.
//! Commons Math digamma and JDK Math.exp/log10 run at their original call sites.
#![allow(non_snake_case)]

/// meanWeights and the ratio passed by log10MeanWeights to Math.log10.
pub fn meanWeights(alpha: f64, sum: f64) -> f64 {
    alpha / sum
}

pub fn log10MeanWeights(alpha: &mut [f64], log10: fn(f64) -> f64) -> crate::failure::HtsResult<()> {
    let invalid = if alpha.is_empty() {
        "Dirichlet parameters must have at least one element"
    } else if !alpha.iter().all(|&x| x >= 0.0) {
        "Dirichlet parameters may not be negative"
    } else if !alpha.iter().all(|x| x.is_finite()) {
        "Dirichlet parameters must be finite"
    } else {
        let sum = alpha.iter().fold(0.0, |a, b| a + b);
        for value in alpha {
            *value = log10(meanWeights(*value, sum));
        }
        return Ok(());
    };
    Err(crate::failure::Failure(3, format!("java.lang.IllegalArgumentException: {invalid}")))
}

/// effectiveLogMultinomialWeights and the exponent used by effectiveMultinomialWeights.
pub fn effectiveLogMultinomialWeights(digamma_alpha: f64, digamma_sum: f64) -> f64 {
    digamma_alpha - digamma_sum
}

pub fn effectiveLog10MultinomialWeights(digamma_alpha: f64, digamma_sum: f64, log10_e: f64) -> f64 {
    effectiveLogMultinomialWeights(digamma_alpha, digamma_sum) * log10_e
}

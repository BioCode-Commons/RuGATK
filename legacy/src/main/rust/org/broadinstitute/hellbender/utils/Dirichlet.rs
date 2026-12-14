//! Arithmetic inside the five Dirichlet weight transformations.
//! Commons Math digamma and JDK Math.exp/log10 run at their original call sites.
#![allow(non_snake_case)]

/// meanWeights and the ratio passed by log10MeanWeights to Math.log10.
pub fn meanWeights(alpha: f64, sum: f64) -> f64 {
    alpha / sum
}

/// effectiveLogMultinomialWeights and the exponent used by effectiveMultinomialWeights.
pub fn effectiveLogMultinomialWeights(digamma_alpha: f64, digamma_sum: f64) -> f64 {
    digamma_alpha - digamma_sum
}

pub fn effectiveLog10MultinomialWeights(
    digamma_alpha: f64,
    digamma_sum: f64,
    log10_e: f64,
) -> f64 {
    effectiveLogMultinomialWeights(digamma_alpha, digamma_sum) * log10_e
}

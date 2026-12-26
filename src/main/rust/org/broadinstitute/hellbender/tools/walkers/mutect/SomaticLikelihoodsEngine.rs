//! Normalization of the Dirichlet prior used for cluster log odds.
#![allow(non_snake_case)]
use commons_math::special::log_gamma;
pub fn logDirichletNormalization(dirichletParams: &[f64]) -> f64 {
    let logNumerator = log_gamma(dirichletParams.iter().fold(0., |sum, x| sum + x));
    let logDenominator = dirichletParams
        .iter()
        .fold(0., |sum, &x| sum + log_gamma(x));
    logNumerator - logDenominator
}

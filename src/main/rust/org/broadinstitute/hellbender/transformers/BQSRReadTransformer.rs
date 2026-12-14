//! BQSR posterior quality reduction; datum implementations retain their cached empirical quality.
#![allow(non_snake_case)]
pub fn hierarchicalBayesianQualityEstimate<E>(
    priorQualityScore: f64,
    read_group: impl FnOnce(f64) -> Result<Option<f64>, E>,
    reported_quality: impl FnOnce(f64) -> Result<Option<f64>, E>,
    special_covariates: impl FnOnce(f64, &mut dyn FnMut(f64)) -> Result<(), E>,
) -> Result<f64, E> {
    let empirical = read_group(priorQualityScore)?.unwrap_or(priorQualityScore);
    let posterior = reported_quality(empirical)?.unwrap_or(empirical);
    let mut delta = 0.0;
    special_covariates(posterior, &mut |quality| delta += quality - posterior)?;
    Ok(posterior + delta)
}

pub fn getBoundedIntegerQual(quality: f64) -> i8 {
    let rounded = (if quality > 0.0 {
        quality + 0.5
    } else {
        quality - 0.5
    }) as i32;
    rounded.clamp(1, 93) as i8
}

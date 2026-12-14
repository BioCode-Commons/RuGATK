//! Arithmetic inside StrandOddsRatio.calculateSOR, after the original integer pseudocounts.

/// The symmetric sum must retain the four divisions of the release expression.
pub fn symmetric_ratio(t00: f64, t01: f64, t11: f64, t10: f64) -> f64 {
    (t00 / t01) * (t11 / t10) + (t01 / t00) * (t10 / t11)
}

/// Both inputs are Java int strand counts converted to double and increased by one.
pub fn strand_ratio(first: f64, second: f64) -> f64 {
    first.min(second) / first.max(second)
}

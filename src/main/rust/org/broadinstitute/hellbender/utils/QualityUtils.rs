//! Phred conversions used by the scalar PairHMM (GATK QualityUtils).

use super::math_utils::pow10;

pub(super) fn qual_to_error_prob_log10(quality: u8) -> f64 {
    -0.1 * f64::from(quality)
}

pub(super) fn qual_to_prob_log10(quality: u8) -> f64 {
    (1.0 - pow10(f64::from(quality) / -10.0)).log10()
}

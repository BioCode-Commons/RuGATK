//! Phred conversions used by the scalar PairHMM (GATK QualityUtils).

use super::jdk_math::JdkMath;

pub(super) fn qual_to_error_prob_log10(quality: u8) -> f64 {
    -0.1 * f64::from(quality)
}

pub(super) fn qual_to_prob_log10(quality: u8, math: &JdkMath<'_>) -> f64 {
    math.log10(1.0 - math.pow10(f64::from(quality) / -10.0))
}

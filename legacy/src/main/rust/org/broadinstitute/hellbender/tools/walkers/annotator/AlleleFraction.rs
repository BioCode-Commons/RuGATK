//! Alternate allele fractions in GATK 4.7.0.0 AlleleFraction.annotate.
use crate::math_utils;

/// The caller owns this fresh conversion of the depth array. The reference entry
/// contributes to the denominator and is omitted from the emitted FORMAT/AF.
pub fn annotate(depths: &mut [f64]) -> bool {
    let sum = math_utils::sum(depths);
    if sum.is_nan() || sum < 0.0 {
        // The original MathUtils validation reports the sum using Java formatting.
        return false;
    }
    for alt in depths.iter_mut().skip(1) {
        *alt /= sum;
    }
    true
}

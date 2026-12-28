//! Capacity boundaries from GATK 4.7.0.0 SetSizeUtils.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::failure::{Failure, HtsResult};

// Largest primes below the successive half-powers of two, 2^8 through 2^31.
// The last entry is capped at the maximum Java array length.
pub const legalSizes: &[usize] = &[
    251, 359, 509, 719, 1021, 1447, 2039, 2887, 4093, 5791, 8191, 11579, 16381, 23167, 32749, 46337, 65521,
    92681, 131071, 185363, 262139, 370723, 524287, 741431, 1048573, 1482907, 2097143, 2965819, 4194301, 5931641,
    8388593, 11863279, 16777213, 23726561, 33554393, 47453111, 67108859, 94906249, 134217689, 189812507,
    268435399, 379625047, 536870909, 759250111, 1073741789, 1518500213, 2147483629,
];

pub fn getLegalSizeAbove(minElements: i64, loadFactor: f64) -> HtsResult<usize> {
    let augmented = (minElements as f64 / loadFactor) as i64;
    legalSizes.iter().copied().find(|&size| size as i64 > augmented)
        .ok_or_else(|| Failure(3,format!(
            "java.lang.IllegalArgumentException: No legal sizes large enough for size {minElements}"
        )))
}
pub fn getLegalSizeBelow(maxElements: i64, loadFactor: f64) -> HtsResult<usize> {
    let augmented = (maxElements as f64 / loadFactor) as i64;
    legalSizes.iter().copied().rev().find(|&size| (size as i64) < augmented)
        .ok_or_else(|| Failure(3,format!(
            "java.lang.IllegalArgumentException: No legal sizes small enough for size {maxElements}"
        )))
}

/// One-argument overload of getLegalSizeAbove(long).
pub fn getLegalSizeAboveDefault(minElements: i64) -> HtsResult<usize> {
    getLegalSizeAbove(minElements, 1.0)
}

/// One-argument overload of getLegalSizeBelow(long).
pub fn getLegalSizeBelowDefault(maxElements: i64) -> HtsResult<usize> {
    getLegalSizeBelow(maxElements, 1.0)
}

//! Window arithmetic for the GATK 4.7.0.0 REF_BASES annotation.
//! String lengths and indices use Java UTF-16 code units.
#![allow(non_snake_case)]

const NUM_BASES_ON_EITHER_SIDE: i32 = 10;
const REFERENCE_CONTEXT_LENGTH: i32 = 2 * NUM_BASES_ON_EITHER_SIDE + 1;

/// Bounds passed to String.substring by annotate(ReferenceContext, VariantContext).
pub fn annotate(variant_start: i32, window_start: i32, bases_length: i32) -> (i32, i32) {
    let basesToDiscardInFront = variant_start
        .wrapping_sub(window_start)
        .wrapping_sub(NUM_BASES_ON_EITHER_SIDE)
        .max(0);
    let endIndex = basesToDiscardInFront
        .wrapping_add(REFERENCE_CONTEXT_LENGTH)
        .min(bases_length);
    (basesToDiscardInFront, endIndex)
}

/// Number of Ns requested from Commons Lang for a short reference window.
pub fn padding(local_bases_length: i32) -> i32 {
    REFERENCE_CONTEXT_LENGTH.wrapping_sub(local_bases_length)
}

/// The original method validates the lengths before asking for the middle substring.
pub fn getNMiddleBases(bases_length: i32, n: i32) -> (i32, i32) {
    let numBasesOnEachSide = n / 2;
    let middleIndex = bases_length / 2;
    (
        middleIndex.wrapping_sub(numBasesOnEachSide),
        middleIndex.wrapping_add(numBasesOnEachSide).wrapping_add(1),
    )
}

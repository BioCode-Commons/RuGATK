//! FragmentLengthFilter.isArtifact after HTSJDK supplies the MFRL values.
#![allow(non_snake_case)]

pub fn isArtifact(alternate: i32, reference: i32, maxMedianFragmentLengthDifference: f64) -> bool {
    // Java int subtraction and Math.abs retain Integer.MIN_VALUE on overflow.
    f64::from(alternate.wrapping_sub(reference).wrapping_abs()) > maxMedianFragmentLengthDifference
}

//! Predicate applied to each allele in the HTSJDK MPOS list.
#![allow(non_snake_case)]

pub fn hasReadPosition(readPos: i32) -> bool {
    readPos > -1
}

/// The JDK stream calls this comparison only after the first unboxing passed
/// hasReadPosition. The release then unboxes the Integer again and reads the limit.
pub fn areAllelesArtifacts(readPos: i32, minMedianReadPosition: f64) -> bool {
    f64::from(readPos) < minMedianReadPosition
}

//! Predicate applied to the alternate alleles of the HTSJDK MBQ list.
#![allow(non_snake_case)]

pub fn areAllelesArtifacts(qual: i32, minMedianBaseQuality: f64) -> bool {
    f64::from(qual) < minMedianBaseQuality
}

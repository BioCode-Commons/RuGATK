//! MultiallelicFilter.isArtifact on the original natural-log tumor odds.
#![allow(non_snake_case)]

const MULTIALLELIC_LOD_THRESHOLD: f64 = 5.0;

pub fn lodPasses(lod: f64) -> bool {
    lod > MULTIALLELIC_LOD_THRESHOLD
}

pub fn isArtifact(numPassingAltAlleles: i64, numAltAllelesThreshold: i32) -> bool {
    numPassingAltAlleles > i64::from(numAltAllelesThreshold)
}

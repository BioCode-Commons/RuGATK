//! Per-allele input to somatic clustering.
#![allow(non_snake_case)]
#[derive(Debug, Clone, Copy)]
pub struct Datum {
    tumorLogOdds: f64,
    artifactProb: f64,
    nonSequencingErrorProb: f64,
    altCount: i32,
    totalCount: i32,
    indelLength: i32,
}
impl Datum {
    pub fn new(
        tumorLogOdds: f64,
        artifactProb: f64,
        nonSomaticProb: f64,
        altCount: i32,
        totalCount: i32,
        indelLength: i32,
    ) -> Self {
        Self {
            tumorLogOdds,
            artifactProb,
            nonSequencingErrorProb: 1. - (1. - artifactProb) * (1. - nonSomaticProb),
            altCount,
            totalCount,
            indelLength,
        }
    }
    pub fn getTumorLogOdds(&self) -> f64 {
        self.tumorLogOdds
    }
    pub fn getArtifactProb(&self) -> f64 {
        self.artifactProb
    }
    pub fn getNonSequencingErrorProb(&self) -> f64 {
        self.nonSequencingErrorProb
    }
    pub fn getAltCount(&self) -> i32 {
        self.altCount
    }
    pub fn getTotalCount(&self) -> i32 {
        self.totalCount
    }
    pub fn getIndelLength(&self) -> i32 {
        self.indelLength
    }
}

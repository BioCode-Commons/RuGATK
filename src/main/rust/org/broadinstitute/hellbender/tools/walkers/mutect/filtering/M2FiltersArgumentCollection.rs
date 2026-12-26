//! M2FiltersArgumentCollection. Priors are natural logarithms, including
//! values explicitly supplied on the command line.
#![allow(non_snake_case)]
use crate::threshold_calculator_native::Strategy;
use std::{f64::consts::LN_10, path::PathBuf};

const DEFAULT_LOG_SNV_PRIOR: f64 = -6. * LN_10;
const DEFAULT_LOG_INDEL_PRIOR: f64 = -7. * LN_10;
#[derive(Clone, Debug)]
pub struct M2FiltersArgumentCollection {
    pub thresholdStrategy: Strategy,
    pub fScoreBeta: f64,
    pub maxFalsePositiveRate: f64,
    pub initialPosteriorThreshold: f64,
    pub mitochondria: bool,
    pub microbial: bool,
    pub maxEventsInRegion: i32,
    pub maxEventsInHaplotype: i32,
    pub numAltAllelesThreshold: i32,
    pub uniqueAltReadCount: i32,
    pub minMedianMappingQuality: i32,
    pub minMedianBaseQuality: i32,
    pub maxMedianFragmentLengthDifference: i32,
    pub minMedianReadPosition: i32,
    pub nRatio: f64,
    pub minReadsOnEachStrand: i32,
    pub minAf: f64,
    pub contaminationTables: Vec<PathBuf>,
    pub contaminationEstimate: f64,
    pub tumorSegmentationTables: Vec<PathBuf>,
    pub readOrientationPriorTarGzs: Vec<PathBuf>,
    pub logSNVPrior: f64,
    pub logIndelPrior: f64,
    pub initialLogPriorOfVariantVersusArtifact: f64,
    pub normalPileupPValueThreshold: f64,
    pub minSlippageLength: i32,
    pub slippageRate: f64,
    pub maxDistanceToFilteredCallOnSameHaplotype: i32,
    pub longIndelLength: i32,
}
impl Default for M2FiltersArgumentCollection {
    fn default() -> Self {
        Self {
            thresholdStrategy: Strategy::OPTIMAL_F_SCORE,
            fScoreBeta: 1.,
            maxFalsePositiveRate: 0.05,
            initialPosteriorThreshold: 0.1,
            mitochondria: false,
            microbial: false,
            maxEventsInRegion: 3,
            maxEventsInHaplotype: 2,
            numAltAllelesThreshold: 1,
            uniqueAltReadCount: 0,
            minMedianMappingQuality: -1,
            minMedianBaseQuality: 20,
            maxMedianFragmentLengthDifference: 10000,
            minMedianReadPosition: 1,
            nRatio: f64::INFINITY,
            minReadsOnEachStrand: 0,
            minAf: 0.,
            contaminationTables: vec![],
            contaminationEstimate: 0.,
            tumorSegmentationTables: vec![],
            readOrientationPriorTarGzs: vec![],
            logSNVPrior: DEFAULT_LOG_SNV_PRIOR,
            logIndelPrior: DEFAULT_LOG_INDEL_PRIOR,
            initialLogPriorOfVariantVersusArtifact: -LN_10,
            normalPileupPValueThreshold: 0.001,
            minSlippageLength: 8,
            slippageRate: 0.1,
            maxDistanceToFilteredCallOnSameHaplotype: 100,
            longIndelLength: 5,
        }
    }
}
impl M2FiltersArgumentCollection {
    pub fn getMinMedianMappingQuality(&mut self) -> i32 {
        if self.minMedianMappingQuality == -1 {
            self.minMedianMappingQuality = if self.microbial { 20 } else { 30 }
        }
        self.minMedianMappingQuality
    }
    pub fn getLogSnvPrior(&self) -> f64 {
        if self.mitochondria && self.logSNVPrior == DEFAULT_LOG_SNV_PRIOR {
            -2.5 * LN_10
        } else {
            self.logSNVPrior
        }
    }
    pub fn getLogIndelPrior(&self) -> f64 {
        if self.mitochondria && self.logIndelPrior == DEFAULT_LOG_INDEL_PRIOR {
            -3.75 * LN_10
        } else {
            self.logIndelPrior
        }
    }
}

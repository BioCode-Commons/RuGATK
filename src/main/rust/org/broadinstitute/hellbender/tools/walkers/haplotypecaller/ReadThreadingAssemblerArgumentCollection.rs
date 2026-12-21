//! Shared settings for constructing and pruning the standard read-threading graph.
#![allow(non_snake_case)]
use crate::{natural_log_utils, reference_types::HtsResult};
use jni::JNIEnv;
#[derive(Clone)]
pub struct ReadThreadingAssemblerArgumentCollection {
    pub kmerSizes: Vec<i32>,
    pub dontIncreaseKmerSizesForCycles: bool,
    pub allowNonUniqueKmersInRef: bool,
    pub numPruningSamples: i32,
    pub minPruneFactor: i32,
    pub minDanglingBranchLength: i32,
    pub minMatchingBasesToDanglingEndRecovery: i32,
    pub maxNumHaplotypesInPopulation: i32,
    pub initialErrorRateForPruning: f64,
    pub pruningLogOddsThreshold: f64,
    pub pruningSeedingLogOddsThreshold: f64,
    pub maxUnprunedVariants: i32,
    pub enableLegacyGraphCycleDetection: bool,
    pub recoverAllDanglingBranches: bool,
    pub pileupErrorCorrectionLogOdds: f64,
    pub errorCorrectReads: bool,
    pub kmerLengthForReadErrorCorrection: i32,
    pub minObservationsForKmerToBeSolid: i32,
}
impl ReadThreadingAssemblerArgumentCollection {
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        let log10 = natural_log_utils::unary(env, "log", 10.0)?;
        Ok(Self {
            kmerSizes: vec![10, 25],
            dontIncreaseKmerSizesForCycles: false,
            allowNonUniqueKmersInRef: false,
            numPruningSamples: 1,
            minPruneFactor: 2,
            minDanglingBranchLength: 4,
            minMatchingBasesToDanglingEndRecovery: -1,
            maxNumHaplotypesInPopulation: 128,
            initialErrorRateForPruning: 0.001,
            pruningLogOddsThreshold: log10,
            pruningSeedingLogOddsThreshold: 4.0 * log10,
            maxUnprunedVariants: 100,
            enableLegacyGraphCycleDetection: false,
            recoverAllDanglingBranches: false,
            pileupErrorCorrectionLogOdds: f64::NEG_INFINITY,
            errorCorrectReads: false,
            kmerLengthForReadErrorCorrection: 25,
            minObservationsForKmerToBeSolid: 20,
        })
    }
}

//! Read-likelihood arguments shared by assembly-based callers.
#![allow(non_snake_case)]
use crate::{
    pairhmm_factory::{Implementation as PairHMM, BASE_QUALITY_SCORE_THRESHOLD},
    pairhmm_likelihood_calculation_engine::{PCRErrorModel, DEFAULT_DYNAMIC_DISQUALIFICATION_SCALE_FACTOR},
    pairhmm_native_argument_collection::PairHMMNativeArgumentCollection,
    pd_pairhmm_native_argument_collection::PDPairHMMNativeArgumentCollection,
    pd_pairhmm::Implementation as PDPairHMM,
    read_likelihood_calculation_engine::{Implementation, DEFAULT_EXPECTED_ERROR_RATE_PER_BASE},
};

pub const BASE_QUALITY_SCORE_THRESHOLD_FULLNAME: &str = "base-quality-score-threshold";
pub const DRAGSTR_PARAMS_PATH_FULLNAME: &str = "dragstr-params-path";
pub const DRAGSTR_HET_HOM_RATIO_FULLNAME: &str = "dragstr-het-hom-ratio";
pub const DONT_USE_DRAGSTR_PAIRHMM_FULLNAME: &str = "dont-use-dragstr-pair-hmm-scores";
pub const DISABLE_CAP_BASE_QUALITIES_TO_MAP_QUALITY_LONG_NAME: &str = "disable-cap-base-qualities-to-map-quality";
pub const ENABLE_DYNAMIC_READ_DISQUALIFICATION_FOR_GENOTYPING_LONG_NAME: &str = "enable-dynamic-read-disqualification-for-genotyping";
pub const EXPECTED_MISMATCH_RATE_FOR_READ_DISQUALIFICATION_LONG_NAME: &str = "expected-mismatch-rate-for-read-disqualification";
pub const LIKELIHOOD_CALCULATION_ENGINE_FULL_NAME: &str = "likelihood-calculation-engine";
pub const PAIR_HMM_GAP_CONTINUATION_PENALTY_LONG_NAME: &str = "pair-hmm-gap-continuation-penalty";
pub const PAIR_HMM_IMPLEMENTATION_LONG_NAME: &str = "pair-hmm-implementation";
pub const DRAGEN_PD_PAIR_HMM_IMPLEMENTATION_LONG_NAME: &str = "dragen-pd-pair-hmm-implementation";
pub const PCR_INDEL_MODEL_LONG_NAME: &str = "pcr-indel-model";
pub const PHRED_SCALED_GLOBAL_READ_MISMAPPING_RATE_LONG_NAME: &str = "phred-scaled-global-read-mismapping-rate";
pub const DISABLE_SYMMETRIC_HMM_NORMALIZING_LONG_NAME: &str = "disable-symmetric-hmm-normalizing";
pub const DYNAMIC_READ_DISQUALIFICATION_THRESHOLD_LONG_NAME: &str = "dynamic-read-disqualification-threshold";
pub const FLOW_HMM_ENGINE_MIN_INDEL_ADJUST_LONG_NAME: &str = "flow-hmm-engine-min-indel-adjust";
pub const FLOW_HMM_ENGINE_FLAT_INSERTION_PENATLY_LONG_NAME: &str = "flow-hmm-engine-flat-insertion-penatly";
pub const FLOW_HMM_ENGINE_FLAT_DELETION_PENATLY_LONG_NAME: &str = "flow-hmm-engine-flat-deletion-penatly";

/// Paths retain their raw GATKPath input until the upstream operation opens them.
#[derive(Clone)]
pub struct LikelihoodEngineArgumentCollection {
    pub likelihoodEngineImplementation: Implementation,
    pub BASE_QUALITY_SCORE_THRESHOLD: i8,
    pub dragstrParams: Option<String>,
    pub dragstrHetHomRatio: i32,
    pub dontUseDragstrPairHMMScores: bool,
    pub gcpHMM: i32,
    pub expectedErrorRatePerBase: f64,
    pub pairHMM: PairHMM,
    /// An explicit null is legal during parsing, but not at PairHMM construction.
    pub pairHMMIsNull: bool,
    pub pdPairHMM: PDPairHMM,
    pub pcrErrorModel: PCRErrorModel,
    pub phredScaledGlobalReadMismappingRate: i32,
    pub disableSymmetricallyNormalizeAllelesToReference: bool,
    pub disableCapReadQualitiesToMapQ: bool,
    pub enableDynamicReadDisqualification: bool,
    pub readDisqualificationThresholdConstant: f64,
    pub pairHmmResultsFile: Option<String>,
    pub pairHMMNativeArgs: PairHMMNativeArgumentCollection,
    pub pdPairHMMNativeArgs: PDPairHMMNativeArgumentCollection,
    pub minUsableIndelScoreToUse: i32,
    pub flatInsertionPenatly: i32,
    pub flatDeletionPenalty: i32,
}

impl Default for LikelihoodEngineArgumentCollection {
    fn default() -> Self {
        Self {
            likelihoodEngineImplementation: Implementation::PairHMM,
            BASE_QUALITY_SCORE_THRESHOLD,
            dragstrParams: None,
            dragstrHetHomRatio: 2,
            dontUseDragstrPairHMMScores: false,
            gcpHMM: 10,
            expectedErrorRatePerBase: DEFAULT_EXPECTED_ERROR_RATE_PER_BASE,
            pairHMM: PairHMM::FASTEST_AVAILABLE,
            pairHMMIsNull: false,
            pdPairHMM: PDPairHMM::FASTEST_AVAILABLE,
            pcrErrorModel: PCRErrorModel::CONSERVATIVE,
            phredScaledGlobalReadMismappingRate: 45,
            disableSymmetricallyNormalizeAllelesToReference: false,
            disableCapReadQualitiesToMapQ: false,
            enableDynamicReadDisqualification: false,
            readDisqualificationThresholdConstant: DEFAULT_DYNAMIC_DISQUALIFICATION_SCALE_FACTOR,
            pairHmmResultsFile: None,
            pairHMMNativeArgs: Default::default(),
            pdPairHMMNativeArgs: Default::default(),
            minUsableIndelScoreToUse: 6,
            flatInsertionPenatly: 45,
            flatDeletionPenalty: 45,
        }
    }
}

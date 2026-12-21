//! FlowBasedArgumentCollection, shared read-flow matrix settings.
#![allow(non_snake_case)]

use jni::objects::GlobalRef;

pub const FLOW_USE_T0_TAG: &str = "flow-use-t0-tag";
pub const REMOVE_LONGER_THAN_ONE_INDELS_LONG_NAME: &str = "flow-remove-non-single-base-pair-indels";
pub const REMOVE_ONE_TO_ZERO_PROBS_LONG_NAME: &str = "flow-remove-one-zero-probs";
pub const NUMBER_OF_POSSIBLE_PROBS_LONG_NAME: &str = "flow-quantization-bins";
pub const FILLING_VALUE_LONG_NAME: &str = "flow-fill-empty-bins-value";
pub const SYMMETRIC_INDELS_LONG_NAME: &str = "flow-symmetric-indel-probs";
pub const REPORT_INS_OR_DEL_LONG_NAME: &str = "flow-report-insertion-or-deletion";
pub const DISALLOW_LARGER_PROBS_LONG_NAME: &str = "flow-disallow-probs-larger-than-call";
pub const LUMP_PROBS_LONG_NAME: &str = "flow-lump-probs";
pub const PROB_SF_LONG_NAME: &str = "flow-probability-scaling-factor";
pub const RETAIN_MAX_N_PROBS_BASE_LONG_NAME: &str = "flow-retain-max-n-probs-base-format";
pub const FLOW_ORDER_CYCLE_LENGTH_LONG_NAME: &str = "flow-order-cycle-length";
pub const FLOW_MATRIX_MODS_LONG_NAME: &str = "flow-matrix-mods";
pub const FLOW_KEEP_BOUNDARY_FLOWS_LONG_NAME: &str = "keep-boundary-flows";

pub const DEFAULT_FILLING_VALUE: f64 = 0.001;
const DEFAULT_QUANTIZATION: i32 = 121;
const DEFAULT_PROB_SCALING_FACTOR: i32 = 10;
const DEFAULT_FLOW_ORDER_CYCLE_LENGTH: i32 = 4;

#[derive(Clone)]
pub struct FlowBasedArgumentCollection {
    pub useT0Tag: bool,
    pub removeLongerThanOneIndels: bool,
    pub removeOneToZeroProbs: bool,
    pub probabilityQuantization: i32,
    pub fillingValue: f64,
    pub symmetricIndels: bool,
    pub onlyInsOrDel: bool,
    pub disallowLargerProbs: bool,
    pub lumpProbs: bool,
    pub retainMaxNProbs: bool,
    pub probabilityScalingFactor: i32,
    pub flowOrderCycleLength: i32,
    // The read converter interprets the original Java String on demand.
    pub flowMatrixMods: Option<GlobalRef>,
    pub keepBoundaryFlows: bool,
}

impl Default for FlowBasedArgumentCollection {
    fn default() -> Self {
        Self {
            useT0Tag: false,
            removeLongerThanOneIndels: false,
            removeOneToZeroProbs: false,
            probabilityQuantization: DEFAULT_QUANTIZATION,
            fillingValue: DEFAULT_FILLING_VALUE,
            symmetricIndels: false,
            onlyInsOrDel: false,
            disallowLargerProbs: false,
            lumpProbs: false,
            retainMaxNProbs: false,
            probabilityScalingFactor: DEFAULT_PROB_SCALING_FACTOR,
            flowOrderCycleLength: DEFAULT_FLOW_ORDER_CYCLE_LENGTH,
            flowMatrixMods: None,
            keepBoundaryFlows: false,
        }
    }
}

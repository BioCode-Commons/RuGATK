//! Arguments shared by the flow SNV quality walker and its command line.
#![allow(non_snake_case)]

pub const MAX_PHRED_SCORE_FULL_NAME: &str = "max-phred-score";
pub const KEEP_SUPPLEMENTARY_ALIGNMENTS_FULL_NAME: &str = "keep-supplementary-alignments";
pub const INCLUDE_QC_FAILED_READ_FULL_NAME: &str = "include-qc-failed-read";
pub const SNVQ_MODE_FULL_NAME: &str = "snvq-mode";
pub const OUTPUT_QUALITY_ATTRIBUTE_FULL_NAME: &str = "output-quality-attribute";
pub const DEBUG_READ_NAME_FULL_NAME: &str = "debug-read-name";
pub const DEBUG_COLLECT_STATS_INTO_FULL_NAME: &str = "debug-collect-stats-into";

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum SnvqModeEnum {
    Legacy,
    Optimistic,
    Pessimistic,
    Geometric,
}

#[derive(Debug, Clone)]
pub struct AddFlowSNVQualityArgumentCollection {
    pub maxPhredScore: f64,
    pub keepSupplementaryAlignments: bool,
    pub includeQcFailedReads: bool,
    pub snvMode: Option<SnvqModeEnum>,
    pub outputQualityAttribute: Option<String>,
    pub debugReadName: Vec<String>,
    pub debugCollectStatsInto: Option<String>,
}

impl Default for AddFlowSNVQualityArgumentCollection {
    fn default() -> Self {
        Self {
            maxPhredScore: f64::NAN,
            keepSupplementaryAlignments: true,
            includeQcFailedReads: true,
            snvMode: Some(SnvqModeEnum::Geometric),
            outputQualityAttribute: None,
            debugReadName: Vec::new(),
            debugCollectStatsInto: None,
        }
    }
}

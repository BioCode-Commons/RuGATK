//! GATK 4.7.0.0 ConcordanceState.java.
#![allow(non_camel_case_types, non_snake_case)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(usize)]
pub enum ConcordanceState {
    TRUE_POSITIVE,
    FALSE_POSITIVE,
    FALSE_NEGATIVE,
    FILTERED_TRUE_NEGATIVE,
    FILTERED_FALSE_NEGATIVE,
}

impl ConcordanceState {
    pub fn getAbbreviation(self) -> &'static str {
        match self {
            Self::TRUE_POSITIVE => "TP",
            Self::FALSE_POSITIVE => "FP",
            Self::FALSE_NEGATIVE => "FN",
            Self::FILTERED_TRUE_NEGATIVE => "FTN",
            Self::FILTERED_FALSE_NEGATIVE => "FFN",
        }
    }
}

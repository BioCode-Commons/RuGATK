//! Scoring for mapped reads in standard and flow libraries.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::mapped,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

#[derive(Clone, Copy)]
pub(crate) enum MarkDuplicatesScoringStrategy {
    SUM_OF_BASE_QUALITIES,
    TOTAL_MAPPED_REFERENCE_LENGTH,
    FLOW_SUM_OF_BASE_QUALITIES,
}
impl MarkDuplicatesScoringStrategy {
    pub(crate) fn valueOf(raw: &str) -> HtsResult<Self> {
        match raw{
            "SUM_OF_BASE_QUALITIES"=>Ok(Self::SUM_OF_BASE_QUALITIES),
            "TOTAL_MAPPED_REFERENCE_LENGTH"=>Ok(Self::TOTAL_MAPPED_REFERENCE_LENGTH),
            "FLOW_SUM_OF_BASE_QUALITIES"=>Ok(Self::FLOW_SUM_OF_BASE_QUALITIES),
            _=>Err(Failure(1,format!("Argument duplicate-scoring-strategy has a bad value: {raw}. '{raw}' is not a valid value for MarkDuplicatesScoringStrategy. Allowed values are Possible values: {{SUM_OF_BASE_QUALITIES, TOTAL_MAPPED_REFERENCE_LENGTH, FLOW_SUM_OF_BASE_QUALITIES}} "))),
        }
    }
    pub(crate) fn score(self, read: &SAMRecord) -> HtsResult<i16> {
        let raw = match self {
            Self::SUM_OF_BASE_QUALITIES => sumOfBaseQualities(read),
            Self::FLOW_SUM_OF_BASE_QUALITIES => crate::flow_based_read_utils_native::flowSumOfBaseQualities(read)?,
            Self::TOTAL_MAPPED_REFERENCE_LENGTH => totalMappedReferenceLength(read)?,
        };
        let penalty = if read.getReadFailsVendorQualityCheckFlag() {
            i16::MIN / 2
        } else {
            0
        };
        Ok((raw.min(i32::from(i16::MAX / 2)) as i16).wrapping_add(penalty))
    }
}
const MIN_BASE_QUAL: i8 = 15;
fn sumOfBaseQualities(read: &SAMRecord) -> i32 {
    read.getBaseQualities()
        .unwrap_or_default()
        .iter()
        .map(|&q| q as i8)
        .filter(|&q| q >= MIN_BASE_QUAL)
        .fold(0i32, |sum, q| sum.wrapping_add(i32::from(q)))
}
fn totalMappedReferenceLength(read: &SAMRecord) -> HtsResult<i32> {
    if !mapped(read) {
        return Ok(0);
    }
    Ok(read.getCigar().map_err(user)?.getReferenceLength())
}

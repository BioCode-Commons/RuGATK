//! Reference window selectors on the SAM read coordinates used by Spark.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct IdentityFunction;
pub const IDENTITY_FUNCTION: IdentityFunction = IdentityFunction;

fn interval(read: &SAMRecord, window: Option<&FixedWindowFunction>) -> HtsResult<SimpleInterval> {
    let contig = (!read.getReadUnmappedFlag()).then(|| read.getReferenceName());
    let mut start = read.getAlignmentStart();
    let mut end = read.getAlignmentEnd().map_err(|e| Failure(3, e.to_string()))?;
    if let Some(w) = window {
        start = start.wrapping_sub(w.leadingWindowBases).max(1);
        end = end.wrapping_add(w.trailingWindowBases);
    }
    SimpleInterval::new(contig, start, end).map_err(|e| Failure(3, e.to_string()))
}

impl IdentityFunction {
    pub fn apply(&self, input: &SAMRecord) -> HtsResult<SimpleInterval> {
        interval(input, None)
    }
}

pub struct FixedWindowFunction {
    leadingWindowBases: i32,
    trailingWindowBases: i32,
}

impl FixedWindowFunction {
    pub fn new(leadingWindowBases: i32, trailingWindowBases: i32) -> Self {
        Self { leadingWindowBases, trailingWindowBases }
    }

    pub fn apply(&self, input: &SAMRecord) -> HtsResult<SimpleInterval> {
        interval(input, Some(self))
    }
}

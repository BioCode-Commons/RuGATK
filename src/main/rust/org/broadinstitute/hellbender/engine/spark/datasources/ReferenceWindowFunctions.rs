//! Reference window selectors on the SAM read coordinates used by Spark.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_constants::{UNSET_CONTIG, UNSET_POSITION},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct IdentityFunction;
pub const IDENTITY_FUNCTION: IdentityFunction = IdentityFunction;

fn interval(read: &SAMRecord, window: Option<&FixedWindowFunction>) -> HtsResult<SimpleInterval> {
    // SAMRecordToGATKReadAdapter hides even a placed unmapped read's coordinates.
    let name = read.getReferenceName();
    let pos = read.getAlignmentStart();
    let (contig, mut start, mut end) = if read.getReadUnmappedFlag()
        || name == UNSET_CONTIG
        || pos == UNSET_POSITION
    {
        (None, UNSET_POSITION, UNSET_POSITION)
    } else {
        let end = read.getAlignmentEnd().map_err(|e| Failure(3, e.to_string()))?;
        (Some(name), pos, end)
    };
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

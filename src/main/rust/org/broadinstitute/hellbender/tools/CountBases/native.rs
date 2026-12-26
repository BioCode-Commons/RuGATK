//! CountBases.java, GATK 4.7.0.0. Count the entire read even when only
//! part of its alignment overlaps a requested interval.
use crate::{
    failure::HtsResult,
    read_walker_native::{getLength, print},
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) fn apply(count: &mut i64, read: &SAMRecord) -> HtsResult<()> {
    *count = count.wrapping_add(i64::from(getLength(read)?));
    Ok(())
}

#[allow(non_snake_case)]
pub(crate) fn onTraversalSuccess(count: i64, output: Option<&str>, _info: bool) -> HtsResult<i64> {
    print(output, count)?;
    Ok(count)
}

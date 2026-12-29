//! CountBases.java, GATK 4.7.0.0. Count the entire read even when only
//! part of its alignment overlaps a requested interval.
use crate::{
    failure::HtsResult,
    optional_text_output_argument_collection::OptionalTextOutputArgumentCollection,
    read_walker_native::getLength,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) fn apply(count: &mut i64, read: &SAMRecord) -> HtsResult<()> {
    apply_length(count, getLength(read)?);
    Ok(())
}

pub(crate) fn apply_length(count: &mut i64, length: i32) {
    *count = count.wrapping_add(i64::from(length));
}

#[allow(non_snake_case)]
pub(crate) fn onTraversalSuccess(count: i64, output: &OptionalTextOutputArgumentCollection<'_>, _info: bool) -> HtsResult<i64> {
    output.print(count)?;
    Ok(count)
}

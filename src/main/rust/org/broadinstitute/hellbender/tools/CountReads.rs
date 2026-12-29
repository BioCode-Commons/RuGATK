//! CountReads.java, GATK 4.7.0.0.
use crate::{
    failure::HtsResult,
    optional_text_output_argument_collection::OptionalTextOutputArgumentCollection,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) fn apply(count: &mut i64, _: &SAMRecord) -> HtsResult<()> {
    count_read(count);
    Ok(())
}

pub(crate) fn count_read(count: &mut i64) {
    *count = count.wrapping_add(1);
}

#[allow(non_snake_case)]
pub(crate) fn onTraversalSuccess(count: i64, output: &OptionalTextOutputArgumentCollection<'_>, info: bool) -> HtsResult<i64> {
    if info {
        eprintln!("CountReads counted {count} total reads");
    }
    output.print(count)?;
    Ok(count)
}

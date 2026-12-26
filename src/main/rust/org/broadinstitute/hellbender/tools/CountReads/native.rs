//! CountReads.java, GATK 4.7.0.0.
use crate::{failure::HtsResult, read_walker_native::print};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) fn apply(count: &mut i64, _: &SAMRecord) -> HtsResult<()> {
    *count = count.wrapping_add(1);
    Ok(())
}

#[allow(non_snake_case)]
pub(crate) fn onTraversalSuccess(count: i64, output: Option<&str>, info: bool) -> HtsResult<i64> {
    if info {
        eprintln!("CountReads counted {count} total reads");
    }
    print(output, count)?;
    Ok(count)
}

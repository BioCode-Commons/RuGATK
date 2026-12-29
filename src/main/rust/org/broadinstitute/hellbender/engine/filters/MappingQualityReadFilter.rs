//! MappingQualityReadFilter.test. The walker binds an absent maximum
//! to i32::MAX and may adjust the lower bound before traversal starts.
use ruhtsjdk::htsjdk::samtools::SAMRecord;

#[inline]
pub(super) fn test(read: &SAMRecord, minimum: i32, maximum: i32) -> bool {
    let mq = read.getMappingQuality();
    mq >= minimum && mq <= maximum
}

//! Predicate on the SAM OD attribute, independent of the duplicate flag.
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct MarkedOpticalDuplicateReadFilter;

impl MarkedOpticalDuplicateReadFilter {
    pub fn test(&self, read: &SAMRecord) -> HtsResult<bool> {
        // The shared native predicate accepts an absent OD, parses present
        // values as Java integers and propagates a read-attribute type error.
        crate::read_walker_native::library::optical::test_native(read)
    }
}

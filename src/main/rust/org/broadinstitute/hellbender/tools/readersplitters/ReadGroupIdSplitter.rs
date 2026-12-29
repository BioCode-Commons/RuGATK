use super::read_group_splitter::ReadGroupSplitter;
use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;

pub(super) struct ReadGroupIdSplitter;
impl ReadGroupSplitter for ReadGroupIdSplitter {
    fn getSplitByFunction(&self) -> fn(&SAMReadGroupRecord) -> Option<&str> {
        SAMReadGroupRecord::getId
    }
}

use super::read_group_splitter::ReadGroupSplitter;
use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;

pub(super) struct SampleNameSplitter;
impl ReadGroupSplitter for SampleNameSplitter {
    fn getSplitByFunction(&self) -> fn(&SAMReadGroupRecord) -> Option<&str> {
        SAMReadGroupRecord::getSample
    }
}

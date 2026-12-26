use super::read_group_splitter::ReadGroupSplitter;
use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;

pub(super) struct LibraryNameSplitter;
impl ReadGroupSplitter for LibraryNameSplitter {
    fn getSplitByFunction(&self) -> fn(&SAMReadGroupRecord) -> Option<&str> {
        SAMReadGroupRecord::getLibrary
    }
}

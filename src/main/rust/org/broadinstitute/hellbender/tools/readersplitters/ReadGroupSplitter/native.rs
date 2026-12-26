use super::reader_splitter::ReaderSplitter;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMReadGroupRecord};

pub(super) trait ReadGroupSplitter {
    fn getSplitByFunction(&self) -> fn(&SAMReadGroupRecord) -> Option<&str>;
}

impl<T: ReadGroupSplitter> ReaderSplitter for T {
    fn getSplitBy<'a>(&self, group: &'a SAMReadGroupRecord) -> Option<&'a str> {
        self.getSplitByFunction()(group)
    }
    fn getSplitsBy<'a>(&self, header: &'a SAMFileHeader) -> Vec<Option<&'a str>> {
        header
            .getReadGroups()
            .iter()
            .map(self.getSplitByFunction())
            .collect()
    }
}

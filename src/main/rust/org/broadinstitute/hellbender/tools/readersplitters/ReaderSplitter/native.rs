use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMReadGroupRecord};

/// A single read group lookup serves all selected splitters.
pub(super) trait ReaderSplitter {
    fn getSplitBy<'a>(&self, group: &'a SAMReadGroupRecord) -> Option<&'a str>;
    fn getSplitsBy<'a>(&self, header: &'a SAMFileHeader) -> Vec<Option<&'a str>>;
}

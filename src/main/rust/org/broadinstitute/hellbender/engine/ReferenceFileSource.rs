//! File-backed ReferenceDataSource with one indexed cache per traversal.
#![allow(non_snake_case)]
use crate::{
    cached_reference_native::CachingIndexedFastaSequenceFile,
    failure::HtsResult,
    reference_data_source_native::ReferenceDataSource,
};
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequence, SAMSequenceDictionary};
use std::path::Path;

pub struct ReferenceFileSource {
    pub(crate) reference: CachingIndexedFastaSequenceFile,
}

impl ReferenceFileSource {
    pub fn new(path: impl AsRef<Path>) -> HtsResult<Self> {
        Self::withPreservedBases(path, false)
    }

    pub fn withPreservedBases(path: impl AsRef<Path>, preserveFileBases: bool) -> HtsResult<Self> {
        Ok(Self {
            reference: CachingIndexedFastaSequenceFile::withPreservedBases(path, preserveFileBases)?,
        })
    }
}

impl ReferenceDataSource for ReferenceFileSource {
    fn queryAndPrefetch(
        &mut self, contig: &str, start: i64, stop: i64,
    ) -> HtsResult<ReferenceSequence> {
        self.reference.getSubsequenceAt(contig, start, stop)
    }

    fn getSequenceDictionary(&self) -> HtsResult<&SAMSequenceDictionary> {
        self.reference.getSequenceDictionary()
    }

    fn close(self) -> HtsResult<()> {
        self.reference.close()
    }
}

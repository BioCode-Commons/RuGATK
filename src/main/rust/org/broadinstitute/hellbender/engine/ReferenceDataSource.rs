//! Indexed FASTA and in-memory interval queries.
#![allow(non_snake_case)]
use crate::{
    byte_array_iterator::ByteArrayIterator,
    failure::{Failure, HtsResult},
    reference_file_source_native::ReferenceFileSource,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequence, SAMSequenceDictionary};
use std::path::Path;

pub fn ofPath(path: impl AsRef<Path>) -> HtsResult<ReferenceFileSource> {
    ReferenceFileSource::new(path)
}

pub fn of(
    path: impl AsRef<Path>, preserveAmbiguityCodesAndCapitalization: bool,
) -> HtsResult<ReferenceFileSource> {
    ReferenceFileSource::withPreservedBases(path, preserveAmbiguityCodesAndCapitalization)
}

pub fn ofBases<'a>(
    bases: crate::utils_reference_bases_native::ReferenceBases<'a, &'a [u8]>,
    dictionary: &'a SAMSequenceDictionary,
) -> crate::reference_memory_source_native::ReferenceMemorySource<'a> {
    crate::reference_memory_source_native::ReferenceMemorySource::new(bases, dictionary)
}

pub trait ReferenceDataSource {
    fn queryAndPrefetch(
        &mut self, contig: &str, start: i64, stop: i64,
    ) -> HtsResult<ReferenceSequence>;

    fn queryAndPrefetchInterval(&mut self, interval: &SimpleInterval) -> HtsResult<ReferenceSequence> {
        self.queryAndPrefetch(
            interval.getContig(),
            interval.getStart().into(),
            interval.getEnd().into(),
        )
    }

    fn query(&mut self, interval: &SimpleInterval) -> HtsResult<ByteArrayIterator<'_>> {
        ByteArrayIterator::prefetched(self.queryAndPrefetchInterval(interval)?)
    }

    fn getSequenceDictionary(&self) -> HtsResult<&SAMSequenceDictionary>;

    fn iterator(&self) -> HtsResult<ByteArrayIterator<'_>> {
        Err(Failure(3, "java.lang.UnsupportedOperationException: Iteration over entire reference not yet implemented".into()))
    }

    fn close(self) -> HtsResult<()> where Self: Sized {
        Ok(())
    }
}

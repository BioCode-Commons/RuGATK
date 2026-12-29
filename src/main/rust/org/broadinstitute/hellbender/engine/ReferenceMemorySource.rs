//! Read-only in-memory reference. All coordinates are relative to the
//! original padded ReferenceBases, including queries on a cropped window.
#![allow(non_snake_case)]
use crate::{
    byte_array_iterator::{validIndex, ByteArrayIterator},
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
};
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequence, SAMSequenceDictionary};

pub struct ReferenceMemorySource<'a> {
    bases: ReferenceBases<'a, &'a [u8]>,
    sequenceDictionary: &'a SAMSequenceDictionary,
}

fn argument(reason: String) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {reason}"))
}

impl<'a> ReferenceMemorySource<'a> {
    pub fn new(
        bases: ReferenceBases<'a, &'a [u8]>,
        referenceSequenceDictionary: &'a SAMSequenceDictionary,
    ) -> Self {
        Self {
            bases,
            sequenceDictionary: referenceSequenceDictionary,
        }
    }

    pub fn getSequenceDictionary(&self) -> &'a SAMSequenceDictionary {
        self.sequenceDictionary
    }

    fn queryBytes(&self, interval: &SimpleInterval) -> HtsResult<ByteArrayIterator<'a>> {
        let startIndex = interval.getStart() - self.bases.getInterval().getStart();
        let stopIndex = startIndex.wrapping_add(interval.size());
        ByteArrayIterator::range(self.bases.getBases(), startIndex, stopIndex)
    }

    /// Existing native callers consume raw bytes. The data source trait
    /// exposes the same range as signed Java bytes.
    pub fn query(&self, interval: &SimpleInterval) -> HtsResult<impl Iterator<Item = u8> + 'a> {
        Ok(self.queryBytes(interval)?.map(|byte| byte as u8))
    }

    /// Returns the dictionary index and the immutable sequence. The target
    /// contig supplies the index, not an additional containment check.
    pub fn queryAndPrefetch(
        &self,
        contig: &str,
        start: i64,
        stop: i64,
    ) -> HtsResult<(i32, &'a [u8])> {
        let contigIndex = self.sequenceDictionary.getSequenceIndex(contig);
        let interval = self.bases.getInterval();
        let startIndex = start.wrapping_sub(i64::from(interval.getStart())) as i32;
        let length = stop.wrapping_sub(start).wrapping_add(1) as i32;
        let bytes = self.bases.getBases();
        let size = interval.size();
        if startIndex == 0 && length == size {
            return Ok((contigIndex, bytes));
        }
        validIndex(startIndex, size)?;
        let end = startIndex.wrapping_add(length);
        if end > size {
            return Err(argument(format!("Asking for stop {stop} on contig {contig} but the ReferenceData only has data until {}.",interval.getEnd())));
        }
        if length < 0 {
            return Err(argument(format!(
                "Asking for stop<start ({stop} < {start})"
            )));
        }
        if end < startIndex {
            return Err(argument(format!("{startIndex} > {end}")));
        }
        Ok((contigIndex, &bytes[startIndex as usize..end as usize]))
    }
}

impl crate::reference_data_source_native::ReferenceDataSource for ReferenceMemorySource<'_> {
    fn queryAndPrefetch(
        &mut self, contig: &str, start: i64, stop: i64,
    ) -> HtsResult<ReferenceSequence> {
        let (index, bytes) = ReferenceMemorySource::queryAndPrefetch(self, contig, start, stop)?;
        Ok(ReferenceSequence::new(contig, index, bytes))
    }

    fn query(&mut self, interval: &SimpleInterval) -> HtsResult<ByteArrayIterator<'_>> {
        self.queryBytes(interval)
    }

    fn getSequenceDictionary(&self) -> HtsResult<&SAMSequenceDictionary> {
        Ok(ReferenceMemorySource::getSequenceDictionary(self))
    }
}

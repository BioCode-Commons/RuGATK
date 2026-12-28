//! ReferenceContext for file-backed traversal. The reader owns a single
//! cache across intervals. Traversal windows are clipped only where the
//! corresponding ReferenceContext overload clips them in GATK.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    reference_data_source_native::{self, ReferenceDataSource},
    reference_file_source_native::ReferenceFileSource,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::path::Path;

const WINDOW: i32 = 10;

pub struct ReferenceContext {
    source: ReferenceFileSource,
}

impl ReferenceContext {
    pub fn new(path: impl AsRef<Path>) -> HtsResult<Self> {
        Ok(Self { source: reference_data_source_native::of(path, false)? })
    }

    pub fn getSequenceDictionary(&self) -> HtsResult<&SAMSequenceDictionary> {
        self.source.getSequenceDictionary()
    }

    fn contigInfo(&self, contig: &str) -> HtsResult<(i32, i32)> {
        let record = self.getSequenceDictionary()?.getSequence(contig).ok_or_else(|| {
            Failure(2, format!(
                "Given reference file does not have data at the requested contig({contig})!"
            ))
        })?;
        Ok((record.getSequenceIndex(), record.getSequenceLength()))
    }

    #[cfg(feature = "jvm-free")]
    pub(crate) fn sequentialBases(
        &mut self,
        contig: &str,
        start: i64,
        stop: i64,
    ) -> HtsResult<&[u8]> {
        self.source.reference.sequentialBases(contig, start, stop)
    }

    /// ReferenceContext.getBases(SimpleInterval) trims to the contig.
    #[cfg(feature = "jvm-free")]
    pub(crate) fn getBases(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> HtsResult<std::borrow::Cow<'_, [u8]>> {
        let (last, record) = self.clippedWindow(contig, start, end)?;
        Ok(self.source.reference.window(contig, start.into(), last, record)?.into_bases())
    }

    #[cfg(feature = "jvm-free")]
    fn clippedWindow(
        &self, contig: &str, start: i32, end: i32,
    ) -> HtsResult<(i64, Option<(i32, i32)>)> {
        let validate = |end| SimpleInterval::validatePositions(Some(contig), start, end)
            .map_err(|e| Failure(3, e.to_string()));
        validate(end)?;
        if self.source.reference.covers(contig, start.into(), end.into()) {
            return Ok((end.into(), None));
        }
        let record = self.contigInfo(contig)?;
        let last = end.min(record.1);
        if last != end {
            validate(last)?;
        }
        Ok((last.into(), Some(record)))
    }

    /// Consume a whole contig directly, including large uncached sequences.
    #[cfg(feature = "jvm-free")]
    pub(crate) fn withContigBases<T>(
        &mut self,
        contig: &str,
        length: i32,
        consume: impl FnOnce(&[u8]) -> HtsResult<T>,
    ) -> HtsResult<T> {
        let (last, record) = self.clippedWindow(contig, 1, length)?;
        let window = self.source.reference.window(contig, 1, last, record)?;
        consume(window.bases())
    }

    /// ReferenceContext.getBases() uses its existing untrimmed window.
    #[cfg(feature = "jvm-free")]
    pub(crate) fn getWindowBases(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> HtsResult<std::borrow::Cow<'_, [u8]>> {
        SimpleInterval::validatePositions(Some(contig), start, end)
            .map_err(|e| Failure(3, e.to_string()))?;
        Ok(self.source.reference.window(contig, start.into(), end.into(), None)?.into_bases())
    }

    /// ReferenceUtils.getRefBaseAtPosition requests exactly one base from
    /// the backing reader, without the traversal context's ten-base padding.
    #[cfg(feature = "jvm-free")]
    pub(crate) fn getRefBaseAtPosition(&mut self, contig: &str, position: i32) -> HtsResult<u8> {
        let pos = i64::from(position);
        if let Some(base) = self.source.reference.cachedBase(contig, pos, pos, position) {
            return Ok(base);
        }
        let window = self.source.reference.window(contig, pos, pos, None)?;
        window.bases().first().copied().ok_or_else(|| Failure(3,
            "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
        ))
    }

    pub fn getBase(&mut self, contig: &str, position: i32) -> HtsResult<u8> {
        self.getBaseForInterval(contig, position, position)
    }

    pub fn getBaseForInterval(&mut self, contig: &str, start: i32, end: i32) -> HtsResult<u8> {
        SimpleInterval::validatePositions(Some(contig), start, end)
            .map_err(|e| Failure(3, e.to_string()))?;
        let first = (i64::from(start) - i64::from(WINDOW)).max(1);
        let last = i64::from(end) + i64::from(WINDOW);
        if let Some(base) = self.source.reference.cachedBase(contig, first, last, start) {
            return Ok(base);
        }

        let record = self.contigInfo(contig)?;
        let first = start.wrapping_sub(WINDOW).max(1);
        let last = end.wrapping_add(WINDOW).min(record.1);
        SimpleInterval::validatePositions(Some(contig), first, last)
            .map_err(|e| Failure(3, e.to_string()))?;
        let offset = (start - first) as usize;
        // Validate and normalize the entire fetched range before indexing.
        let window = self.source.reference.window(contig, first.into(), last.into(), Some(record))?;
        let bases = window.bases();
        bases.get(offset).copied().ok_or_else(|| Failure(3, format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {offset} out of bounds for length {}",
            bases.len()
        )))
    }

    pub(crate) fn resetWindow(&mut self) {
        self.source.reference.resetWindow();
    }

    pub fn close(self) -> HtsResult<()> {
        self.source.close()
    }
}

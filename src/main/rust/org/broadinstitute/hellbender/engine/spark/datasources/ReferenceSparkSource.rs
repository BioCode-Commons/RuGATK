//! Dictionary lookup is independent of fetching an indexed sequence.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
};
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequenceFile, SAMSequenceDictionary};

pub(crate) fn readReferenceBases<'i>(
    file: &mut dyn ReferenceSequenceFile,
    interval: &'i SimpleInterval,
    missing: impl FnOnce() -> Failure,
) -> HtsResult<ReferenceBases<'i>> {
    let sequence = file.getSubsequenceAt(
        interval.getContig(),
        i64::from(interval.getStart()),
        i64::from(interval.getEnd()),
    )
    .map_err(|error| Failure(3, error.toString()))?
    .ok_or_else(missing)?;
    ReferenceBases::new(sequence, interval)
}

pub trait ReferenceSparkSource {
    fn getReferenceBases<'i>(&self, interval: &'i SimpleInterval) -> HtsResult<ReferenceBases<'i>>;

    fn getReferenceSequenceDictionary(
        &self,
        optReadSequenceDictionaryToMatch: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Option<SAMSequenceDictionary>>;

    // Keep ownership of the HTSJDK allocation when exposing its bytes.
    fn getBases<'i>(&self, window: &'i SimpleInterval) -> HtsResult<impl AsRef<[u8]> + 'i> {
        crate::basic_reference::BasicReference::getBases(self, window)
    }
}

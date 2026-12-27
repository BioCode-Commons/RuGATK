//! Dictionary lookup is independent of fetching an indexed sequence.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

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

//! The caller resolves distributed files once per partition. Read intervals
//! remain absent for unplaced reads and mapped reads with invalid coordinates.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_context::ReadWalkerContext,
    read_walker_native::mapped,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub const FEATURE_CACHE_LOOKAHEAD: i32 = 1_000;
pub fn requiresReads() -> bool {
    true
}
pub fn getReadInterval(read: &SAMRecord) -> HtsResult<Option<SimpleInterval>> {
    if !mapped(read) {
        return Ok(None);
    }
    let contig = Some(read.getReferenceName());
    let start = read.getAlignmentStart();
    let end = read
        .getAlignmentEnd()
        .map_err(|e| Failure(3, e.to_string()))?;
    if !SimpleInterval::isValid(contig, start, end) {
        return Ok(None);
    }
    SimpleInterval::new(contig, start, end)
        .map(Some)
        .map_err(|e| Failure(3, e.to_string()))
}
pub struct ReadPartition<'r, I, F> {
    reads: I,
    reference: Option<&'r mut ReferenceContext>,
    features: Option<&'r mut F>,
}
pub fn getReadsFunction<'a, 'r, F, I: Iterator<Item = &'a SAMRecord>>(
    reads: I,
    reference: Option<&'r mut ReferenceContext>,
    features: Option<&'r mut F>,
) -> ReadPartition<'r, I, F> {
    ReadPartition {
        reads,
        reference,
        features,
    }
}
impl<'a, I: Iterator<Item = &'a SAMRecord>, F> ReadPartition<'_, I, F> {
    pub fn nextContext(&mut self) -> HtsResult<Option<ReadWalkerContext<'a, '_, F>>> {
        let Some(read) = self.reads.next() else {
            return Ok(None);
        };
        Ok(Some(ReadWalkerContext::new(
            read,
            getReadInterval(read)?,
            self.reference.as_deref_mut(),
            self.features.as_deref_mut(),
        )))
    }
}
pub fn getReads<'a, F>(
    reads: impl IntoIterator<Item = &'a SAMRecord>,
    reference: Option<&mut ReferenceContext>,
    features: Option<&mut F>,
    mut processReads: impl FnMut(ReadWalkerContext<'a, '_, F>) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut partition = getReadsFunction(reads.into_iter(), reference, features);
    while let Some(context) = partition.nextContext()? {
        processReads(context)?;
    }
    Ok(())
}

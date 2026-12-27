//! Same-shard range queries preserve encounter order and return borrowed
//! records. A secondary query uses the shard, not an additional BAM lookup.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_context::{ReadFeatureContext, ReadReferenceContext},
    read_walker_native::mapped,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub struct IntervalWalkerContext<'a, 'r, F> {
    readsContext: ReadsContext<'a>,
    reference: Option<&'r mut ReferenceContext>,
    features: Option<&'r mut F>,
}
impl<'a, 'r, F> IntervalWalkerContext<'a, 'r, F> {
    pub fn new(
        interval: &'a SimpleInterval,
        reads: &'a [SAMRecord],
        reference: Option<&'r mut ReferenceContext>,
        features: Option<&'r mut F>,
    ) -> Self {
        Self {
            readsContext: ReadsContext { interval, reads },
            reference,
            features,
        }
    }
    pub fn getInterval(&self) -> &'a SimpleInterval {
        self.readsContext.interval
    }
    pub fn getReadsContext(&self) -> &ReadsContext<'a> {
        &self.readsContext
    }
    pub fn getReferenceContext(&mut self) -> ReadReferenceContext<'_> {
        ReadReferenceContext {
            interval: Some(self.readsContext.interval),
            reference: self.reference.as_deref_mut(),
        }
    }
    pub fn getFeatureContext(&mut self) -> ReadFeatureContext<'_, F> {
        ReadFeatureContext {
            interval: Some(self.readsContext.interval),
            source: self.features.as_deref_mut(),
        }
    }
}
pub struct ReadsContext<'a> {
    interval: &'a SimpleInterval,
    reads: &'a [SAMRecord],
}
impl<'a> ReadsContext<'a> {
    pub fn getInterval(&self) -> &'a SimpleInterval {
        self.interval
    }
    pub fn hasBackingDataSource(&self) -> bool {
        true
    }
    pub fn iterator(&self) -> impl Iterator<Item = HtsResult<&'a SAMRecord>> + '_ {
        self.query(self.interval)
    }
    pub fn query<'q>(
        &'q self,
        interval: &'q SimpleInterval,
    ) -> impl Iterator<Item = HtsResult<&'a SAMRecord>> + 'q {
        self.reads.iter().filter_map(move |read| {
            if !mapped(read)
                || read.getReferenceName() != interval.getContig()
                || read.getAlignmentStart() > interval.getEnd()
            {
                return None;
            }
            match read.getAlignmentEnd() {
                Ok(end) => (end >= interval.getStart()).then_some(Ok(read)),
                Err(e) => Some(Err(Failure(3, e.to_string()))),
            }
        })
    }
}

//! Partition functions for IntervalWalkerSpark. The distributed sharder
//! supplies the ordered records for each boundary before context creation.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, interval_walker_context::IntervalWalkerContext,
    reference_context_native::ReferenceContext, shard_boundary::ShardBoundary,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
#[derive(Default)]
pub struct IntervalWalkerSpark {
    pub shuffle: bool,
}
impl IntervalWalkerSpark {
    pub fn requiresIntervals(&self) -> bool {
        true
    }
    pub fn getIntervals<T>(
        &self,
        intervals: &[SimpleInterval],
        shard: impl FnOnce(Vec<ShardBoundary>, i32, bool) -> HtsResult<T>,
    ) -> HtsResult<T> {
        let bounds = intervals
            .iter()
            .map(|i| ShardBoundary::new(i.clone(), i.clone()))
            .collect::<HtsResult<Vec<_>>>()?;
        shard(bounds, i32::MAX, self.shuffle)
    }
}
pub fn getIntervalsFunction<'a, 'r, F>(
    boundary: &'a ShardBoundary,
    reads: &'a [SAMRecord],
    reference: Option<&'r mut ReferenceContext>,
    features: Option<&'r mut F>,
) -> IntervalWalkerContext<'a, 'r, F> {
    IntervalWalkerContext::new(boundary.getInterval(), reads, reference, features)
}

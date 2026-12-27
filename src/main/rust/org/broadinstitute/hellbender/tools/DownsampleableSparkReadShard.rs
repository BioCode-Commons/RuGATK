//! One traversal owns one downsampler, as in each Spark map invocation.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, positional_downsampler_native::PositionalDownsampler,
    reads_downsampling_iterator_native::ReadsDownsamplingIterator, shard::Shard,
    shard_boundary::ShardBoundary, simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub struct DownsampleableSparkReadShard<'a> {
    boundaries: ShardBoundary,
    reads: &'a [SAMRecord],
    downsampler: Option<PositionalDownsampler<'a>>,
}
impl<'a> DownsampleableSparkReadShard<'a> {
    pub fn new(
        boundaries: ShardBoundary,
        reads: &'a [SAMRecord],
        downsampler: Option<PositionalDownsampler<'a>>,
    ) -> Self {
        Self {
            boundaries,
            reads,
            downsampler,
        }
    }
    pub fn iterator(self) -> ReadsDownsamplingIterator<'a> {
        ReadsDownsamplingIterator::new(self.reads, self.downsampler)
    }
}
impl Shard for DownsampleableSparkReadShard<'_> {
    fn getInterval(&self) -> &SimpleInterval {
        self.boundaries.getInterval()
    }
    fn getPaddedInterval(&self) -> &SimpleInterval {
        self.boundaries.getPaddedSpan()
    }
}
impl<'a> IntoIterator for DownsampleableSparkReadShard<'a> {
    type Item = HtsResult<&'a SAMRecord>;
    type IntoIter = ReadsDownsamplingIterator<'a>;
    fn into_iter(self) -> Self::IntoIter {
        self.iterator()
    }
}

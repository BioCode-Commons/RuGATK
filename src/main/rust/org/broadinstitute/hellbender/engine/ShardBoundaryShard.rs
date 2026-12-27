//! A shard with its original bounds and the overlapping records in encounter order.
#![allow(non_snake_case)]
use crate::{shard::Shard, shard_boundary::ShardBoundary, simple_interval::SimpleInterval};

pub struct ShardBoundaryShard<I> {
    shardBoundary: ShardBoundary,
    locatables: I,
}

impl<I: IntoIterator> ShardBoundaryShard<I> {
    pub fn new(shardBoundary: ShardBoundary, locatables: I) -> Self {
        Self { shardBoundary, locatables }
    }
    pub fn getShardBoundary(&self) -> &ShardBoundary {
        &self.shardBoundary
    }
}

impl<I: IntoIterator> Shard for ShardBoundaryShard<I> {
    fn getInterval(&self) -> &SimpleInterval {
        self.shardBoundary.getInterval()
    }
    fn getPaddedInterval(&self) -> &SimpleInterval {
        self.shardBoundary.getPaddedSpan()
    }
}

impl<I: IntoIterator> IntoIterator for ShardBoundaryShard<I> {
    type Item = I::Item;
    type IntoIter = I::IntoIter;
    fn into_iter(self) -> Self::IntoIter {
        self.locatables.into_iter()
    }
}

impl<'a, I> IntoIterator for &'a ShardBoundaryShard<I>
where
    &'a I: IntoIterator,
{
    type Item = <&'a I as IntoIterator>::Item;
    type IntoIter = <&'a I as IntoIterator>::IntoIter;
    fn into_iter(self) -> Self::IntoIter {
        (&self.locatables).into_iter()
    }
}

//! Expose each span of an ordinary shard as a singleton slice.
#![allow(non_snake_case)]
use crate::{
    multi_interval_shard::MultiIntervalShard, shard::Shard, simple_interval::SimpleInterval,
};
use std::slice;

pub struct ShardToMultiIntervalShardAdapter<S> {
    shard: S,
}

impl<S: Shard> ShardToMultiIntervalShardAdapter<S> {
    pub fn new(shard: S) -> Self {
        Self { shard }
    }
}

impl<S: Shard> MultiIntervalShard for ShardToMultiIntervalShardAdapter<S> {
    fn getIntervals(&self) -> &[SimpleInterval] {
        slice::from_ref(self.shard.getInterval())
    }
    fn getPaddedIntervals(&self) -> &[SimpleInterval] {
        slice::from_ref(self.shard.getPaddedInterval())
    }
}

impl<S: Shard> Shard for ShardToMultiIntervalShardAdapter<S> {
    fn getInterval(&self) -> &SimpleInterval {
        self.shard.getInterval()
    }
    fn getPaddedInterval(&self) -> &SimpleInterval {
        self.shard.getPaddedInterval()
    }
}

impl<S: Shard> IntoIterator for ShardToMultiIntervalShardAdapter<S> {
    type Item = S::Item;
    type IntoIter = S::IntoIter;
    fn into_iter(self) -> Self::IntoIter {
        self.shard.into_iter()
    }
}

impl<'a, S: Shard> IntoIterator for &'a ShardToMultiIntervalShardAdapter<S>
where
    &'a S: IntoIterator,
{
    type Item = <&'a S as IntoIterator>::Item;
    type IntoIter = <&'a S as IntoIterator>::IntoIter;
    fn into_iter(self) -> Self::IntoIter {
        (&self.shard).into_iter()
    }
}

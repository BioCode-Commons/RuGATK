//! A shard may cover multiple disjoint intervals. Padding may merge neighbors.
#![allow(non_snake_case)]
use crate::simple_interval::SimpleInterval;

pub trait MultiIntervalShard: IntoIterator {
    fn getIntervals(&self) -> &[SimpleInterval];
    fn getPaddedIntervals(&self) -> &[SimpleInterval];
}

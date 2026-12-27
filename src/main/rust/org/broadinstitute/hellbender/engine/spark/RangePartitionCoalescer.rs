//! Coalesce a contiguous range of physical parent partitions per output
//! partition. This is independent of the subsequent reduction of output files.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use std::ops::RangeInclusive;

pub(crate) struct RangePartitionCoalescer {
    parentPartitions: usize,
    // SparkSharder sorts shards by their start partition before coalescing.
    // Only the current group's maximum end can still change in a local scan.
    group: Option<RangeInclusive<usize>>,
}

impl RangePartitionCoalescer {
    pub(crate) fn new(parentPartitions: usize) -> Self {
        Self { parentPartitions, group: None }
    }

    /// Equivalent to taking the max end for each start index, then slicing
    /// parent.partitions[start..=maxEnd]. Empty parents inside a range retain
    /// their original indices. The local reader has no preferred executors.
    pub(crate) fn coalesce(
        &mut self,
        maxPartitions: usize,
        start: usize,
        end: usize,
    ) -> HtsResult<&RangeInclusive<usize>> {
        if maxPartitions != self.parentPartitions {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Cannot use RangePartitionCoalescer with a different number of partitions to the parent RDD.".into()));
        }
        if start > end || end >= self.parentPartitions {
            return Err(Failure(69, "Invalid Spark parent partition range.".into()));
        }
        let current = self.group.get_or_insert(start..=end);
        if start < *current.start() {
            return Err(Failure(69, "Non-monotonic Spark partition layout.".into()));
        }
        if start != *current.start() || end > *current.end() {
            *current = start..=end;
        }
        Ok(current)
    }
}

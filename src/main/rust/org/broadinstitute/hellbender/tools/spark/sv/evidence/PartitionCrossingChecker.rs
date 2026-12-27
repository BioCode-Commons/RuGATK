//! The neighboring partition, not the current one, determines each boundary.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, sv_interval::SVInterval};

#[derive(Clone, Copy, Debug)]
pub struct PartitionBounds {
    pub firstContigID: i32,
    pub firstStart: i32,
    pub lastContigID: i32,
    pub lastEnd: i32,
}
impl PartitionBounds {
    pub const UNMAPPED: i32 = i32::MAX;
}

#[derive(Clone, Copy, Debug)]
pub struct PartitionCrossingChecker {
    beginningContigID: i32,
    beginningPosition: i32,
    endingContigID: i32,
    endingPosition: i32,
}
impl Default for PartitionCrossingChecker {
    fn default() -> Self {
        Self { beginningContigID: -1, beginningPosition: 0, endingContigID: -1, endingPosition: 0 }
    }
}
impl PartitionCrossingChecker {
    pub fn new(partitionIdx: usize, bounds: &[PartitionBounds], boundaryWidth: i32) -> HtsResult<Self> {
        if partitionIdx >= bounds.len() {
            return Err(Failure(3, format!("Partition {partitionIdx} outside metadata bounds.")));
        }
        let (beginningContigID, beginningPosition) = if partitionIdx > 0
            && bounds[partitionIdx-1].lastContigID != PartitionBounds::UNMAPPED
        {
            let b = bounds[partitionIdx-1];
            (b.lastContigID, b.lastEnd.wrapping_add(boundaryWidth))
        } else {
            (PartitionBounds::UNMAPPED, -1)
        };
        let (endingContigID, endingPosition) = if partitionIdx+1 < bounds.len()
            && bounds[partitionIdx+1].firstContigID != PartitionBounds::UNMAPPED
        {
            let b = bounds[partitionIdx+1];
            (b.firstContigID, b.firstStart.wrapping_sub(boundaryWidth))
        } else {
            (PartitionBounds::UNMAPPED, i32::MAX)
        };
        Ok(Self { beginningContigID, beginningPosition, endingContigID, endingPosition })
    }
    pub fn onBoundary(self, interval: SVInterval) -> bool {
        self.onLeadingBoundary(interval) || self.onTrailingBoundary(interval)
    }
    pub fn onLeadingBoundary(self, interval: SVInterval) -> bool {
        interval.contig == self.beginningContigID && interval.start < self.beginningPosition
    }
    pub fn onTrailingBoundary(self, interval: SVInterval) -> bool {
        interval.contig == self.endingContigID && interval.end >= self.endingPosition
    }
}

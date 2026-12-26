//! Fields shared by scored fragments and read pairs.
#![allow(non_snake_case)]
use super::TransientFieldPhysicalLocation;
pub(crate) struct PairedEnds<'a> {
    pub(crate) name: &'a str,
    // Spark's partition index is a non-negative Java int. The high bit
    // stores the first end's orientation without growing this hot record.
    partitionAndStrand: u32,
    pub(crate) score: i16,
    pub(crate) location: TransientFieldPhysicalLocation,
}
impl<'a> PairedEnds<'a> {
    pub(crate) fn new(name: &'a str, partitionIndex: u32, score: i16, read1Reverse: bool) -> Self {
        debug_assert!(partitionIndex <= i32::MAX as u32);
        Self {
            name,
            partitionAndStrand: partitionIndex | (u32::from(read1Reverse) << 31),
            score,
            location: TransientFieldPhysicalLocation::default(),
        }
    }
    pub(crate) fn getScore(&self) -> i16 {
        self.score
    }
    pub(crate) fn isRead1ReverseStrand(&self) -> bool {
        self.partitionAndStrand >> 31 != 0
    }
    pub(crate) fn getPartitionIndex(&self) -> usize {
        (self.partitionAndStrand & i32::MAX as u32) as usize
    }
}

//! Fields shared by scored fragments and read pairs.
#![allow(non_snake_case)]
use super::TransientFieldPhysicalLocation;
pub(crate) struct PairedEnds<'a> {
    pub(crate) name: &'a str,
    pub(crate) score: i16,
    pub(crate) read1Reverse: bool,
    pub(crate) location: TransientFieldPhysicalLocation,
}
impl<'a> PairedEnds<'a> {
    pub(crate) fn new(name: &'a str, score: i16, read1Reverse: bool) -> Self {
        Self {
            name,
            score,
            read1Reverse,
            location: TransientFieldPhysicalLocation::default(),
        }
    }
    pub(crate) fn getScore(&self) -> i16 {
        self.score
    }
    pub(crate) fn isRead1ReverseStrand(&self) -> bool {
        self.read1Reverse
    }
}

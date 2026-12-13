//! Closed, one-based locations used by the local read-header interval traversal.
#![allow(non_snake_case)]
#[derive(Debug, Clone, Copy, Eq, PartialEq, Ord, PartialOrd)]
pub(crate) struct GenomeLoc {
    pub index: i32,
    pub start: i32,
    pub stop: i32,
    pub length: i32,
}
impl GenomeLoc {
    pub(crate) const UNMAPPED: Self = Self {
        index: i32::MAX,
        start: 0,
        stop: 0,
        length: 0,
    };
    pub(crate) fn isBefore(self, other: Self) -> bool {
        self.index < other.index || (self.index == other.index && self.stop < other.start)
    }
    pub(crate) fn intersect(self, other: Self) -> Self {
        Self {
            start: self.start.max(other.start),
            stop: self.stop.min(other.stop),
            ..self
        }
    }
}

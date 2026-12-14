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

    pub(crate) fn overlapsP(self, other: Self) -> bool {
        self.index == other.index && self.start <= other.stop && other.start <= self.stop
    }

    /// For overlapping locations, return the right remainder before the left, as in Java.
    pub(crate) fn subtract(self, other: Self) -> Vec<Self> {
        if self == Self::UNMAPPED {
            return vec![Self::UNMAPPED];
        }
        let mut pieces = Vec::new();
        if other.stop < self.stop {
            pieces.push(Self {
                start: other.stop + 1,
                ..self
            });
        }
        if other.start > self.start {
            pieces.push(Self {
                stop: other.start - 1,
                ..self
            });
        }
        pieces
    }

    pub(crate) fn toString(self, contig: &str) -> String {
        match (self.start, self.stop) {
            (1, i32::MAX) => contig.to_owned(),
            (start, end) if start == end || end == i32::MAX => format!("{contig}:{start}"),
            (start, end) => format!("{contig}:{start}-{end}"),
        }
    }
}

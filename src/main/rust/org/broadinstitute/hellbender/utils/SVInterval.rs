//! Half-open intervals used by structural variant evidence.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use std::fmt;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct SVInterval {
    pub(crate) contig: i32,
    pub(crate) start: i32,
    pub(crate) end: i32,
}
impl SVInterval {
    pub fn new(contig: i32, start: i32, end: i32) -> HtsResult<Self> {
        for (name, value) in [("contig", contig), ("start", start), ("end", end)] {
            if value < 0 {
                return Err(Failure(
                    3,
                    format!(
                        "java.lang.IllegalArgumentException: provided {name} is negative: {value}"
                    ),
                ));
            }
        }
        // The Java constructor permits end < start for short fragments.
        Ok(Self { contig, start, end })
    }
    pub fn getContig(self) -> i32 { self.contig }
    pub fn getStart(self) -> i32 { self.start }
    pub fn getEnd(self) -> i32 { self.end }
    pub fn midpoint(self) -> i32 { self.start.wrapping_add(self.end) / 2 }
    pub fn getStartLocation(self) -> crate::sv_location::SVLocation {
        crate::sv_location::SVLocation::new(self.contig, self.start)
    }
    pub fn hashCode(self) -> i32 {
        self.contig.wrapping_mul(47).wrapping_mul(47)
            .wrapping_add(self.start).wrapping_mul(47)
            .wrapping_add(self.end).wrapping_mul(47)
    }
    pub(crate) fn getLength(self) -> i32 {
        self.end - self.start
    }
    pub(crate) fn overlaps(self, that: Self) -> bool {
        self.contig == that.contig && self.start < that.end && that.start < self.end
    }
    pub(crate) fn isUpstreamOf(self, that: Self) -> bool {
        self.contig < that.contig || (self.contig == that.contig && self.end <= that.start)
    }
    pub(crate) fn gapLen(self, that: Self) -> i32 {
        if self.contig == that.contig {
            that.start - self.end
        } else {
            i32::MAX
        }
    }
    pub(crate) fn overlapLen(self, that: Self) -> i32 {
        if self.contig != that.contig {
            0
        } else {
            (self.end.min(that.end) - self.start.max(that.start)).max(0)
        }
    }
    pub fn intersect(self, that: Self) -> Option<Self> {
        self.overlaps(that).then(|| Self {
            contig: self.contig,
            start: self.start.max(that.start),
            end: self.end.min(that.end),
        })
    }
    pub(crate) fn join(self, that: Self) -> Self {
        debug_assert_eq!(self.contig, that.contig);
        Self {
            contig: self.contig,
            start: self.start.min(that.start),
            end: self.end.max(that.end),
        }
    }
}
impl fmt::Display for SVInterval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}[{}:{}]", self.contig, self.start, self.end)
    }
}

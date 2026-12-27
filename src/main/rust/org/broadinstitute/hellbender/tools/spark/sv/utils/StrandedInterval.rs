//! Half-open reference interval with its breakpoint orientation.
#![allow(non_snake_case)]
use crate::sv_interval::SVInterval;
use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StrandedInterval {
    interval: SVInterval,
    strand: bool,
}
impl StrandedInterval {
    pub fn new(interval: SVInterval, strand: bool) -> Self {
        Self { interval, strand }
    }
    pub fn getInterval(self) -> SVInterval { self.interval }
    pub fn getStrand(self) -> bool { self.strand }
    pub fn hashCode(self) -> i32 {
        self.interval.hashCode().wrapping_mul(31).wrapping_add(i32::from(self.strand))
    }
}
impl fmt::Display for StrandedInterval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "StrandedInterval{{interval={}, strand={}}}", self.interval, self.strand)
    }
}

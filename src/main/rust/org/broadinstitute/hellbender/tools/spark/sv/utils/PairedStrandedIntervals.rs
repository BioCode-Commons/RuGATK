//! An oriented breakpoint and its distal target.
#![allow(non_snake_case)]
use crate::stranded_interval::StrandedInterval;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PairedStrandedIntervals {
    left: StrandedInterval,
    right: StrandedInterval,
}
impl PairedStrandedIntervals {
    pub fn new(left: StrandedInterval, right: StrandedInterval) -> Self {
        Self { left, right }
    }
    pub fn getLeft(self) -> StrandedInterval { self.left }
    pub fn getRight(self) -> StrandedInterval { self.right }
    pub fn hashCode(self) -> i32 {
        self.left.hashCode().wrapping_mul(31).wrapping_add(self.right.hashCode())
    }
}

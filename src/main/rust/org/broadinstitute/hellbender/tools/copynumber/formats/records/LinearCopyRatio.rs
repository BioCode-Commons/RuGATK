#![allow(non_snake_case)]
use crate::{
    copy_ratio::{doubleHash, equalDouble},
    simple_interval::{Locatable, SimpleInterval},
};

#[derive(Clone, Debug)]
pub struct LinearCopyRatio {
    interval: SimpleInterval,
    linearCopyRatio: f64,
}
impl LinearCopyRatio {
    pub fn new(interval: SimpleInterval, linearCopyRatio: f64) -> Self {
        Self {
            interval,
            linearCopyRatio,
        }
    }
    pub fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub fn getContig(&self) -> &str {
        self.interval.getContig()
    }
    pub fn getStart(&self) -> i32 {
        self.interval.getStart()
    }
    pub fn getEnd(&self) -> i32 {
        self.interval.getEnd()
    }
    pub fn getLinearCopyRatio(&self) -> f64 {
        self.linearCopyRatio
    }
    pub fn hashCode(&self) -> i32 {
        31_i32
            .wrapping_add(self.interval.hashCode())
            .wrapping_mul(31)
            .wrapping_add(doubleHash(self.linearCopyRatio))
    }
}
impl PartialEq for LinearCopyRatio {
    fn eq(&self, other: &Self) -> bool {
        self.interval == other.interval && equalDouble(self.linearCopyRatio, other.linearCopyRatio)
    }
}
impl Eq for LinearCopyRatio {}
impl Locatable for LinearCopyRatio {
    fn getContig(&self) -> Option<&str> {
        Some(self.getContig())
    }
    fn getStart(&self) -> i32 {
        self.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.getEnd()
    }
    fn contains(&self, other: &SimpleInterval) -> bool {
        self.interval.contains(Some(other))
    }
}
impl std::fmt::Display for LinearCopyRatio {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.interval)
    }
}

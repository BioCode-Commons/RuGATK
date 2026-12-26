//! ShardBoundary identity is independent of which span is being queried.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, simple_interval::SimpleInterval};
use rupicard_jdk::java::lang::object::{JavaEq, JavaHash};

#[derive(Clone)]
pub(crate) struct ShardBoundary {
    interval: SimpleInterval,
    paddedSpan: SimpleInterval,
    padded: bool,
}

impl ShardBoundary {
    pub(crate) fn new(interval: SimpleInterval, paddedSpan: SimpleInterval) -> HtsResult<Self> {
        if !paddedSpan.contains(Some(&interval)) {
            return Err("interval must be contained within paddedSpan".into());
        }
        Ok(Self {
            interval,
            paddedSpan,
            padded: false,
        })
    }

    pub(crate) fn paddedShardBoundary(mut self) -> Self {
        self.padded = true;
        self
    }
    pub(crate) fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub(crate) fn getPaddedSpan(&self) -> &SimpleInterval {
        &self.paddedSpan
    }
    pub(crate) fn getEnd(&self) -> i32 {
        (if self.padded {
            self.getPaddedSpan()
        } else {
            self.getInterval()
        })
        .getEnd()
    }

    // java.util.Objects.hash(interval, paddedSpan)
    pub(crate) fn hashCode(&self) -> i32 {
        31_i32
            .wrapping_add(self.interval.hashCode())
            .wrapping_mul(31)
            .wrapping_add(self.paddedSpan.hashCode())
    }
}

impl PartialEq for ShardBoundary {
    fn eq(&self, other: &Self) -> bool {
        self.interval == other.interval && self.paddedSpan == other.paddedSpan
    }
}
impl Eq for ShardBoundary {}

impl JavaHash for ShardBoundary {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}
impl JavaEq for ShardBoundary {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}

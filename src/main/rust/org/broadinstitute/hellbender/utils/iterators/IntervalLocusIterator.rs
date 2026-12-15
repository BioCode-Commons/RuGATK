//! One-base sharding of the supplied intervals, in input order.
#![allow(non_snake_case)]
use crate::{
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use std::{ops::RangeInclusive, vec::IntoIter};

pub struct IntervalLocusIterator {
    intervalIterator: IntoIter<SimpleInterval>,
    pub currentInterval: Option<SimpleInterval>,
    baseLocationIterator: Option<RangeInclusive<i32>>,
}

impl IntervalLocusIterator {
    pub fn new(intervals: Option<Vec<SimpleInterval>>) -> HtsResult<Self> {
        let mut iter = Self {
            intervalIterator: intervals
                .ok_or_else(|| {
                    Failure(
                        3,
                        "java.lang.IllegalArgumentException: Input iterator cannot be null".into(),
                    )
                })?
                .into_iter(),
            currentInterval: None,
            baseLocationIterator: None,
        };
        iter.advanceCurrentInterval();
        Ok(iter)
    }
    fn advanceCurrentInterval(&mut self) {
        self.currentInterval = self.intervalIterator.next();
        self.baseLocationIterator = self
            .currentInterval
            .as_ref()
            .map(Self::createBaseLocationIterator);
    }
    fn createBaseLocationIterator(fullInterval: &SimpleInterval) -> RangeInclusive<i32> {
        fullInterval.getStart()..=fullInterval.getEnd()
    }
    pub fn hasNext(&self) -> bool {
        self.currentInterval.is_some()
            && (self
                .baseLocationIterator
                .as_ref()
                .is_some_and(|it| !it.is_empty())
                || self.intervalIterator.len() > 0)
    }
    // Preserve the Java exception on exhaustion instead of returning None.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> HtsResult<SimpleInterval> {
        if !self.hasNext() {
            return Err(Failure(3, "java.util.NoSuchElementException".into()));
        }
        if self
            .baseLocationIterator
            .as_ref()
            .is_some_and(|it| it.is_empty())
        {
            self.advanceCurrentInterval();
        }
        let pos = self
            .baseLocationIterator
            .as_mut()
            .and_then(Iterator::next)
            .expect("available base");
        let interval = self.currentInterval.as_ref().expect("current interval");
        SimpleInterval::new(Some(interval.getContig()), pos, pos)
            .map_err(|e| Failure(3, e.to_string()))
    }
}

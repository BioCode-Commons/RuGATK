//! Split each incoming interval relative to its own start and queue one shard ahead.
#![allow(non_snake_case)]
use crate::{
    interval_utils::{beginOfShard, endOfShard, shardIndex},
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};

pub struct ShardedIntervalIterator<'a, I> {
    intervals: I,
    shardSize: i32,
    currentInterval: Option<&'a SimpleInterval>,
    currentOffsetInCurrentInterval: i32,
    lastOffsetInCurrentInterval: i32,
    shardedInterval: Option<SimpleInterval>,
}

impl<'a, I: Iterator<Item = &'a SimpleInterval>> ShardedIntervalIterator<'a, I> {
    pub fn new(intervals: I, shardSizeInBases: i32) -> HtsResult<Self> {
        if shardSizeInBases <= 0 {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Invalid shard size.  Must be greater than zero."
                    .into(),
            ));
        }
        let mut iter = Self {
            intervals,
            shardSize: shardSizeInBases,
            currentInterval: None,
            currentOffsetInCurrentInterval: 0,
            lastOffsetInCurrentInterval: 0,
            shardedInterval: None,
        };
        iter.advanceInterval()?;
        Ok(iter)
    }

    fn advanceInterval(&mut self) -> HtsResult<()> {
        self.currentInterval = self.intervals.next();
        if let Some(interval) = self.currentInterval {
            self.currentOffsetInCurrentInterval = shardIndex(1, self.shardSize);
            self.lastOffsetInCurrentInterval = shardIndex(interval.size(), self.shardSize);
            self.shardedInterval = Some(self.calculateShardedInterval(interval)?);
        } else {
            self.lastOffsetInCurrentInterval = 0;
            self.shardedInterval = None;
        }
        Ok(())
    }

    fn calculateShardedInterval(&self, interval: &SimpleInterval) -> HtsResult<SimpleInterval> {
        let index = self.currentOffsetInCurrentInterval;
        let base = interval.getStart().wrapping_sub(1);
        let start = base.wrapping_add(beginOfShard(index, self.shardSize));
        let end = base.wrapping_add(endOfShard(index, self.shardSize));
        SimpleInterval::new(Some(interval.getContig()), start, end.min(interval.getEnd()))
            .map_err(|e| Failure(3, e.to_string()))
    }

    pub fn hasNext(&self) -> bool {
        self.shardedInterval.is_some()
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> HtsResult<SimpleInterval> {
        let result = self
            .shardedInterval
            .take()
            .ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))?;
        // Java keeps the current shard in place if prefetching its successor fails.
        if let Err(error) = self.advanceShardInInterval() {
            self.shardedInterval = Some(result);
            return Err(error);
        }
        Ok(result)
    }

    fn advanceShardInInterval(&mut self) -> HtsResult<()> {
        self.currentOffsetInCurrentInterval = self.currentOffsetInCurrentInterval.wrapping_add(1);
        if self.currentOffsetInCurrentInterval > self.lastOffsetInCurrentInterval {
            return self.advanceInterval();
        }
        if let Some(interval) = self.currentInterval {
            self.shardedInterval = Some(self.calculateShardedInterval(interval)?);
        }
        Ok(())
    }
}

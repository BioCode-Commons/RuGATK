//! Immutable query bounds for one local read shard. The caller retains
//! the shared read source. All padded intervals form a single query.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, interval_utils::assembly::getIntervalsWithFlanks,
    multi_interval_shard::MultiIntervalShard, queryname_sam::exception,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceDictionary};

pub struct MultiIntervalLocalReadShard<'a, F> {
    readsSource: &'a F,
    intervals: Vec<SimpleInterval>,
    // No second allocation for a shard without padding.
    paddedIntervals: Option<Vec<SimpleInterval>>,
}
impl<'a, F> MultiIntervalLocalReadShard<'a, F> {
    pub fn new(
        intervals: &[SimpleInterval],
        intervalPadding: i32,
        dictionary: &SAMSequenceDictionary,
        readsSource: &'a F,
    ) -> HtsResult<Self> {
        if intervalPadding < 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "intervalPadding must be >= 0",
            ));
        }
        // Merge independently: padding can make initially disjoint loci abut.
        let merged = getIntervalsWithFlanks(intervals, 0, dictionary)?;
        let paddedIntervals = if intervalPadding == 0 {
            None
        } else {
            Some(getIntervalsWithFlanks(
                intervals,
                intervalPadding,
                dictionary,
            )?)
        };
        Ok(Self {
            readsSource,
            intervals: merged,
            paddedIntervals,
        })
    }

    /// A mutable SamReader can lend a stream only until its next query.
    /// Keep this borrow inside one shard, without materializing the records.
    pub(crate) fn withReads<T>(
        &self,
        query: impl FnOnce(&F, &[SimpleInterval], &[SimpleInterval]) -> T,
    ) -> T {
        query(
            self.readsSource,
            &self.intervals,
            self.paddedIntervals.as_deref().unwrap_or(&self.intervals),
        )
    }

    /// Invoke the reader factory anew on each traversal. It owns the pre-filter,
    /// filter and post-filter transformer chain. Do not query each span separately.
    pub fn iterator<I>(&self) -> I
    where
        F: Fn(&[SimpleInterval]) -> I,
        I: Iterator<Item = HtsResult<SAMRecord>>,
    {
        (self.readsSource)(self.getPaddedIntervals())
    }
}
impl<F, I> IntoIterator for MultiIntervalLocalReadShard<'_, F>
where
    F: Fn(&[SimpleInterval]) -> I,
    I: Iterator<Item = HtsResult<SAMRecord>>,
{
    type Item = HtsResult<SAMRecord>;
    type IntoIter = I;
    fn into_iter(self) -> I {
        self.iterator()
    }
}
impl<F, I> MultiIntervalShard for MultiIntervalLocalReadShard<'_, F>
where
    F: Fn(&[SimpleInterval]) -> I,
    I: Iterator<Item = HtsResult<SAMRecord>>,
{
    fn getIntervals(&self) -> &[SimpleInterval] {
        &self.intervals
    }
    fn getPaddedIntervals(&self) -> &[SimpleInterval] {
        self.paddedIntervals.as_deref().unwrap_or(&self.intervals)
    }
}

//! Walk two sorted streams, retaining one input item and the current interval.
#![allow(non_snake_case)]

use crate::{
    close_at_end_iterator::Cursor,
    failure::{Failure, HtsResult},
    simple_interval::{Locatable, SimpleInterval},
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::cmp::Ordering;

/// NoProgress is distinct from a Java exception. The original loop cannot
/// advance when the current names differ but both dictionary indices and
/// both coordinates are equal. Do not reject aliases before reaching a tie.
#[derive(Debug)]
pub enum IterationError {
    Failure(Failure),
    NoProgress,
}

impl From<Failure> for IterationError {
    fn from(error: Failure) -> Self {
        Self::Failure(error)
    }
}

pub struct IntervalOverlappingIterator<'a, I: Cursor> {
    iterator: I,
    intervals: std::slice::Iter<'a, SimpleInterval>,
    currentInterval: Option<&'a SimpleInterval>,
    dictionary: &'a SAMSequenceDictionary,
    next: Option<I::Item>,
}

fn invalid(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

impl<'a, I: Cursor> IntervalOverlappingIterator<'a, I>
where
    I::Item: Locatable,
{
    pub fn new(
        iterator: I,
        intervals: &'a [SimpleInterval],
        dictionary: &'a SAMSequenceDictionary,
    ) -> Result<Self, IterationError> {
        Self::newChecked(Some(iterator), Some(intervals), Some(dictionary))
    }

    pub fn newChecked(
        iterator: Option<I>,
        intervals: Option<&'a [SimpleInterval]>,
        dictionary: Option<&'a SAMSequenceDictionary>,
    ) -> Result<Self, IterationError> {
        let missing = || invalid("Null object is not allowed here.");
        let iterator = iterator.ok_or_else(missing)?;
        let mut intervals = intervals.ok_or_else(|| {
            invalid("The collection is null: collection must not be null or empty.")
        })?.iter();
        let first = intervals.next().ok_or_else(|| {
            invalid("The collection is empty: collection must not be null or empty.")
        })?;
        let dictionary = dictionary.ok_or_else(missing)?;
        let mut result = Self {
            iterator,
            intervals,
            currentInterval: Some(first),
            dictionary,
            next: None,
        };
        let _ = result.advance()?;
        Ok(result)
    }

    pub fn hasNext(&self) -> bool {
        self.next.is_some()
    }

    pub fn next(&mut self) -> Result<I::Item, IterationError> {
        if !Self::hasNext(self) {
            return Err(Failure(3, "java.util.NoSuchElementException".into()).into());
        }
        Ok(self.advance()?.expect("prefetched item"))
    }

    // The Java class inherits both methods directly from Iterator.
    pub fn remove(&mut self) -> Result<(), IterationError> {
        Err(Failure(3, "java.lang.UnsupportedOperationException: remove".into()).into())
    }

    pub fn forEachRemaining(
        &mut self,
        mut action: impl FnMut(I::Item) -> HtsResult<()>,
    ) -> Result<(), IterationError> {
        while self.hasNext() {
            // next() finishes prefetching before calling the consumer.
            // A failed consumer must not exhaust the remaining input.
            action(self.next()?)?;
        }
        Ok(())
    }

    fn read(iterator: &mut I) -> HtsResult<Option<I::Item>> {
        if iterator.hasNext()? {
            iterator.next().map(Some)
        } else {
            Ok(None)
        }
    }

    fn advance(&mut self) -> Result<Option<I::Item>, IterationError> {
        // Advance the input only once for an item spanning several intervals.
        // Replace the previous item only after the first read succeeds.
        let previous = std::mem::replace(&mut self.next, Self::read(&mut self.iterator)?);
        while let (Some(interval), Some(item)) = (self.currentInterval, self.next.as_ref()) {
            if interval.overlaps(Some(item)) {
                return Ok(previous);
            }
            // IntervalUtils.compareLocatables consults the dictionary only
            // when overlaps failed, even if a contig is unknown.
            let first = self.dictionary.getSequenceIndex(interval.getContig());
            let second = self.dictionary.getSequenceIndex(item.getContig());
            if first == -1 || second == -1 {
                return Err(invalid(
                    "Can't do comparison because Locatables' contigs not found in sequence dictionary",
                ).into());
            }
            match first.cmp(&second)
                .then_with(|| interval.getStart().cmp(&item.getStart()))
                .then_with(|| interval.getEnd().cmp(&item.getEnd()))
            {
                Ordering::Less => self.currentInterval = self.intervals.next(),
                Ordering::Greater => self.next = Self::read(&mut self.iterator)?,
                // Equal endpoints under different aliases can compare equal
                // without overlapping. Neither input could advance in that case.
                Ordering::Equal => {
                    self.next = None;
                    return Err(IterationError::NoProgress);
                }
            }
        }
        self.next = None;
        Ok(previous)
    }
}

impl<I: Cursor> Iterator for IntervalOverlappingIterator<'_, I>
where
    I::Item: Locatable,
{
    type Item = Result<I::Item, IterationError>;

    fn next(&mut self) -> Option<Self::Item> {
        IntervalOverlappingIterator::hasNext(self).then(|| IntervalOverlappingIterator::next(self))
    }
}

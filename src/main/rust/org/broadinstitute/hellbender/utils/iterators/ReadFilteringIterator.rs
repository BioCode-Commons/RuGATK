//! ReadFilteringIterator: a read is not delivered until the next passing
//! read (or end of input) has been found.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct ReadFilteringIterator<I, F> {
    nestedIterator: I,
    readFilter: F,
    nextRead: Option<SAMRecord>,
}

impl<I, F> ReadFilteringIterator<I, F>
where
    I: Iterator<Item = HtsResult<SAMRecord>>,
    F: FnMut(&SAMRecord) -> HtsResult<bool>,
{
    pub fn new(nestedIterator: I, readFilter: F) -> HtsResult<Self> {
        let mut result = Self { nestedIterator, readFilter, nextRead: None };
        result.nextRead = result.loadNextRead()?;
        Ok(result)
    }

    pub fn newChecked(nestedIterator: Option<I>, readFilter: Option<F>) -> HtsResult<Self> {
        let null = || {
            Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            )
        };
        Self::new(nestedIterator.ok_or_else(null)?, readFilter.ok_or_else(null)?)
    }

    pub fn hasNext(&self) -> bool {
        self.nextRead.is_some()
    }

    pub fn next(&mut self) -> HtsResult<SAMRecord> {
        if !self.hasNext() {
            return Err(Failure(3, "java.util.NoSuchElementException: Iterator exhausted".into()));
        }
        let next = self.loadNextRead()?;
        Ok(std::mem::replace(&mut self.nextRead, next).expect("prefetched read"))
    }

    fn loadNextRead(&mut self) -> HtsResult<Option<SAMRecord>> {
        for candidate in self.nestedIterator.by_ref() {
            let candidate = candidate?;
            if (self.readFilter)(&candidate)? {
                return Ok(Some(candidate));
            }
        }
        Ok(None)
    }

    pub fn iterator(&mut self) -> &mut Self {
        self
    }
}

impl<I, F> Iterator for ReadFilteringIterator<I, F>
where
    I: Iterator<Item = HtsResult<SAMRecord>>,
    F: FnMut(&SAMRecord) -> HtsResult<bool>,
{
    type Item = HtsResult<SAMRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        self.hasNext().then(|| ReadFilteringIterator::next(self))
    }
}

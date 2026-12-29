//! SamReaderQueryingIterator: optimize mapped intervals once, then open an
//! optional unmapped query on the same reader after the first cursor closes.
#![allow(non_snake_case)]

use super::Reads;
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    traversal_parameters::TraversalParameters,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{QueryInterval, SAMRecord, SAMSequenceDictionary, SamReader};
use std::{
    cell::Cell,
    future::{poll_fn, Future},
    rc::Rc,
    task::{Context, Poll, Waker},
};

const NUMBER_OF_TRAVESAL_INTERVALS_WORTH_LOGGING_A_DEBUG_MESSAGE_OF_THEIR_PREPARATION: usize = 1000;

// Independent indexed queries share the same conversion and optimization as
// the read-ahead iterator, without fetching an extra record for a visitor.
pub(super) fn convertSimpleIntervalToQueryInterval(
    dictionary: &SAMSequenceDictionary,
    interval: &SimpleInterval,
) -> HtsResult<QueryInterval> {
    let name = interval.getContig();
    let index = dictionary.getSequenceIndex(name);
    if index == -1 {
        return Err(user(format!("Contig {name} not present in reads sequence dictionary")));
    }
    QueryInterval::new(index, interval.getStart(), interval.getEnd()).map_err(user)
}

pub(super) fn prepareMappedIntervals<'a>(
    dictionary: &SAMSequenceDictionary,
    intervals: impl ExactSizeIterator<Item = &'a SimpleInterval>,
) -> HtsResult<Vec<QueryInterval>> {
    let mut raw = Vec::with_capacity(intervals.len());
    for interval in intervals {
        raw.push(convertSimpleIntervalToQueryInterval(dictionary, interval)?);
    }
    Ok(QueryInterval::optimizeIntervals(&mut raw))
}

enum Intervals {
    Single([QueryInterval; 1]),
    Multiple(Vec<QueryInterval>),
}

impl Intervals {
    fn as_slice(&self) -> &[QueryInterval] {
        match self {
            Self::Single(one) => one,
            Self::Multiple(many) => many,
        }
    }
}

struct Active<'r>(Reads<'r>);

impl Drop for Active<'_> {
    fn drop(&mut self) {
        self.0.close();
    }
}

enum Cursor<'r> {
    Single(Active<'r>),
    Sequential(Box<dyn FnMut(bool) -> HtsResult<Option<SAMRecord>> + 'r>),
}

pub struct SamReaderQueryingIterator<'r> {
    currentIterator: Option<Cursor<'r>>,
    nextRecord: Option<SAMRecord>,
}

impl<'r> SamReaderQueryingIterator<'r> {
    pub fn newChecked<'input: 'r>(
        reader: Option<&'r mut impl SamReader<'input>>,
        queryIntervals: Option<&[SimpleInterval]>,
        queryUnmapped: bool,
    ) -> HtsResult<Self> {
        let reader = reader.ok_or_else(|| Failure(
            3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        ))?;
        Self::new(reader, queryIntervals, queryUnmapped)
    }

    pub fn new<'input: 'r>(
        reader: &'r mut impl SamReader<'input>,
        queryIntervals: Option<&[SimpleInterval]>,
        queryUnmapped: bool,
    ) -> HtsResult<Self> {
        let queries = Self::prepareQueryIntervals(reader, queryIntervals.unwrap_or_default())?;
        let currentIterator = match (queries, queryUnmapped) {
            (None, false) => None,
            (Some(intervals), true) => Some(Self::sequential(reader, intervals)),
            (single, _) => Some(Cursor::Single(loadNextIterator(reader, single.as_ref())?)),
        };
        Self::prefetch(currentIterator)
    }

    /// Keep the data source's index checks and error translation when it
    /// has already opened a query.
    pub(crate) fn fromQuery(query: Reads<'r>) -> HtsResult<Self> {
        Self::prefetch(Some(Cursor::Single(Active(query))))
    }

    fn prefetch(currentIterator: Option<Cursor<'r>>) -> HtsResult<Self> {
        let mut result = Self { currentIterator, nextRecord: None };
        result.nextRecord = result.loadNextRecord()?;
        Ok(result)
    }

    pub fn fromTraversal<'input: 'r>(
        reader: &'r mut impl SamReader<'input>,
        params: &TraversalParameters<'_>,
    ) -> HtsResult<Self> {
        Self::new(
            reader, Some(params.getIntervalsForTraversal()), params.traverseUnmappedReads(),
        )
    }

    fn prepareQueryIntervals<'input>(
        reader: &impl SamReader<'input>,
        raw: &[SimpleInterval],
    ) -> HtsResult<Option<Intervals>> {
        if raw.is_empty() {
            return Ok(None);
        }
        if raw.len() >= NUMBER_OF_TRAVESAL_INTERVALS_WORTH_LOGGING_A_DEBUG_MESSAGE_OF_THEIR_PREPARATION
            && crate::command_line_program_native::debugEnabled()
        {
            eprintln!("DEBUG SamReaderQueryingIterator - Preparing intervals for traversal");
        }
        let dictionary = reader.getFileHeader()
            .ok_or_else(|| Failure(3, "java.lang.IllegalStateException: File reader is closed".into()))?
            .getSequenceDictionary();
        // A single interval is already optimized, and is the common case
        // for a variant's ReadsContext. Avoid two one-element vectors.
        Ok(Some(match raw {
            [only] => Intervals::Single([
                convertSimpleIntervalToQueryInterval(dictionary, only)?,
            ]),
            _ => Intervals::Multiple(prepareMappedIntervals(dictionary, raw.iter())?),
        }))
    }

    // Only a two-phase traversal needs this state machine. The first cursor
    // exclusively borrows the reader until close, including on early return.
    // A synchronous poll yields one record. No task or worker is spawned.
    fn sequential<'input: 'r>(
        reader: &'r mut impl SamReader<'input>,
        intervals: Intervals,
    ) -> Cursor<'r> {
        struct Exchange {
            record: Cell<Option<SAMRecord>>,
            close: Cell<bool>,
        }
        let output = Rc::new(Exchange { record: Cell::new(None), close: Cell::new(false) });
        let state = Rc::clone(&output);
        let mut task = Box::pin(async move {
            for query in [Some(&intervals), None] {
                let mut active = Some(loadNextIterator(reader, query)?);
                poll_fn(|context| {
                    if state.close.replace(false) {
                        active = None;
                        context.waker().wake_by_ref();
                        return Poll::Pending;
                    }
                    match active.as_mut().and_then(|cursor| cursor.0.next()) {
                        Some(Ok(record)) => {
                            state.record.set(Some(record));
                            context.waker().wake_by_ref();
                            Poll::Pending
                        }
                        Some(Err(error)) => Poll::Ready(Err(error)),
                        None => Poll::Ready(Ok(())),
                    }
                }).await?;
                drop(active);
            }
            Ok::<(), Failure>(())
        });
        let mut done = false;
        Cursor::Sequential(Box::new(move |close| {
            if done {
                return Ok(None);
            }
            output.close.set(close);
            match task.as_mut().poll(&mut Context::from_waker(Waker::noop())) {
                Poll::Pending => Ok(output.record.take()),
                Poll::Ready(status) => {
                    done = true;
                    status.map(|()| None)
                }
            }
        }))
    }

    fn loadNextRecord(&mut self) -> HtsResult<Option<SAMRecord>> {
        let next = match self.currentIterator.as_mut() {
            Some(Cursor::Single(active)) => active.0.next().transpose()?,
            Some(Cursor::Sequential(step)) => step(false)?,
            None => return Ok(None),
        };
        if next.is_none() {
            self.currentIterator = None;
        }
        Ok(next)
    }

    pub fn hasNext(&self) -> bool {
        self.nextRecord.is_some()
    }

    pub fn next(&mut self) -> HtsResult<SAMRecord> {
        if !self.hasNext() {
            return Err(Failure(3, "java.util.NoSuchElementException: Iterator is exhausted".into()));
        }
        let next = self.loadNextRecord()?;
        Ok(std::mem::replace(&mut self.nextRecord, next).expect("prefetched record"))
    }

    pub fn close(&mut self) -> HtsResult<()> {
        // The original closes the active cursor without discarding the
        // prefetched record or opening the next phase.
        if let Some(Cursor::Sequential(step)) = self.currentIterator.as_mut() {
            let _ = step(true)?;
        } else {
            self.currentIterator = None;
        }
        Ok(())
    }

    pub fn iterator(&mut self) -> &mut Self {
        self
    }
}

impl Iterator for SamReaderQueryingIterator<'_> {
    type Item = HtsResult<SAMRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        self.hasNext().then(|| SamReaderQueryingIterator::next(self))
    }
}

impl crate::close_at_end_iterator::Cursor for SamReaderQueryingIterator<'_> {
    type Item = SAMRecord;

    fn hasNext(&mut self) -> HtsResult<bool> {
        Ok(SamReaderQueryingIterator::hasNext(self))
    }

    fn next(&mut self) -> HtsResult<SAMRecord> {
        SamReaderQueryingIterator::next(self)
    }
}

fn loadNextIterator<'r, 'input: 'r>(
    reader: &'r mut impl SamReader<'input>,
    intervals: Option<&Intervals>,
) -> HtsResult<Active<'r>> {
    let cursor = match intervals {
        Some(query) => reader.queryOverlapping(query.as_slice()),
        None => reader.queryUnmapped(),
    };
    Reads::open(cursor, true).map(Active)
}

//! GATK 4.7.0.0 single-interval traversal with empty pileups for uncovered bases.
#![allow(non_snake_case)]

use crate::{
    assembly_region::RegionAlignmentContext as AlignmentContext,
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::util::PeekableIterator;

/// Use the engine's owned context to move each pileup out of lookahead.
/// Already covered positions retain the original interval and all read data.
pub struct AllLocusIterator<I: Iterator<Item = AlignmentContext>> {
    nestedLocusIterator: PeekableIterator<I>,
    interval: SimpleInterval,
    currentPosition: i32,
    nextPileup: Option<AlignmentContext>,
}

impl<I: Iterator<Item = AlignmentContext>> AllLocusIterator<I> {
    pub fn new(interval: SimpleInterval, nestedLocusIterator: I) -> HtsResult<Self> {
        let nestedLocusIterator = PeekableIterator::new(nestedLocusIterator);
        // Java checks only the first context, even if it precedes this interval.
        if nestedLocusIterator.peek().is_some_and(|context| {
            context.interval.getContig() != interval.getContig()
        }) {
            return Err(Failure(3,
                "java.lang.IllegalArgumentException: Locus iterator must be over the same contig as the interval provided".into(),
            ));
        }
        let mut iter = Self {
            currentPosition: interval.getStart(),
            interval,
            nestedLocusIterator,
            nextPileup: None,
        };
        iter.nextPileup = iter.advance()?;
        Ok(iter)
    }

    pub fn newChecked(
        interval: Option<SimpleInterval>,
        nestedLocusIterator: Option<I>,
    ) -> HtsResult<Self> {
        let null = || Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        );
        Self::new(interval.ok_or_else(null)?, nestedLocusIterator.ok_or_else(null)?)
    }

    pub fn hasNext(&self) -> bool {
        self.nextPileup.is_some()
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> HtsResult<AlignmentContext> {
        if !self.hasNext() {
            return Err(Failure(3,
                "java.util.NoSuchElementException: next() called when there are no more items".into(),
            ));
        }
        let following = self.advance()?;
        Ok(std::mem::replace(&mut self.nextPileup, following).expect("available pileup"))
    }

    fn advance(&mut self) -> HtsResult<Option<AlignmentContext>> {
        if self.currentPosition > self.interval.getEnd() {
            // The caller may depend on the entire source being consumed
            // before next() returns the last in-interval pileup.
            while self.nestedLocusIterator.hasNext() {
                let _ = self.nestedLocusIterator.next();
            }
            return Ok(None);
        }

        while self.nestedLocusIterator.peek().is_some_and(|context| {
            context.interval.getStart() < self.currentPosition
        }) {
            let _ = self.nestedLocusIterator.next();
        }
        let result = match self.nestedLocusIterator.peek() {
            Some(context) if context.interval.getStart() == self.currentPosition => {
                self.nestedLocusIterator.next()
            }
            _ => Some(self.createEmptyAlignmentContextForPosition(self.currentPosition)?),
        };
        self.currentPosition = self.currentPosition.wrapping_add(1);
        Ok(result)
    }

    fn createEmptyAlignmentContextForPosition(&self, position: i32) -> HtsResult<AlignmentContext> {
        let interval = SimpleInterval::new(Some(self.interval.getContig()), position, position)
            .map_err(|error| Failure(3, error.to_string()))?;
        Ok(AlignmentContext { interval, elements: Vec::new() })
    }

    pub fn remove(&mut self) -> HtsResult<()> {
        Err(Failure(3,
            "java.lang.UnsupportedOperationException: remove() not supported".into(),
        ))
    }
}

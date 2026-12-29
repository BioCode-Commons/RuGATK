//! Stream uncovered loci in traversal order without buffering a whole interval.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    locus_walker_context::LocusWalkerContext,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};

pub(crate) struct IntervalAlignmentContextIterator {
    intervals: std::vec::IntoIter<SimpleInterval>,
    currentInterval: Option<SimpleInterval>,
    position: i32,
}

impl IntervalAlignmentContextIterator {
    pub(crate) fn new(intervals: Vec<SimpleInterval>) -> Self {
        let mut iter = Self { intervals: intervals.into_iter(), currentInterval: None, position: 0 };
        iter.advanceIntervalLocus();
        iter
    }

    fn advanceIntervalLocus(&mut self) {
        self.currentInterval = self.intervals.next();
        if let Some(interval) = &self.currentInterval {
            self.position = interval.getStart();
        }
    }

    /// An observed site is emitted by the caller, never a second time here.
    /// None at end of stream drains all trailing intervals.
    pub(crate) fn advanceAlignmentContextToCurrentInterval(
        &mut self,
        observed: Option<(&str, i32)>,
        reference: &mut Option<ReferenceContext>,
        emit: &mut impl FnMut(LocusWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        while let Some(interval) = &self.currentInterval {
            let hit = observed == Some((interval.getContig(), self.position));
            if !hit {
                let base = reference.as_mut()
                    .map(|r| r.getBase(interval.getContig(), self.position)).transpose()?;
                emit(LocusWalkerContext::empty(interval.getContig(), self.position, base))?;
            }
            if self.position == interval.getEnd() {
                self.advanceIntervalLocus();
            } else {
                self.position += 1;
            }
            if hit {
                break;
            }
        }
        Ok(())
    }
}

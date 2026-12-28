//! Bridge a MultiIntervalShard to the existing un-downsampled locus walker.
//! Queue only observed loci. An uncovered stretch is traversed one base at a time.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state::ActivityProfileState as State,
    assembly_region_evaluator::{AlignmentContext, AssemblyRegionEvaluator, FeatureContext},
    failure::{Failure, HtsResult},
    locus_walker_context::{ContextIterator, PileupElement},
    multi_interval_shard::MultiIntervalShard,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use std::{collections::VecDeque, ops::Deref};
pub(crate) fn exhausted() -> Failure {
    Failure(
        3,
        "java.util.NoSuchElementException: next() called when there were no more elements".into(),
    )
}
pub(crate) fn unsupported() -> Failure {
    Failure(
        3,
        "java.lang.UnsupportedOperationException: remove() not supported by AssemblyRegionIterator"
            .into(),
    )
}

pub(crate) struct Observed {
    pub(crate) interval: SimpleInterval,
    pub(crate) elements: Vec<PileupElement>,
}
pub struct ActivityProfileStateIterator<'a, E, F = (), R = &'a SAMRecord> {
    reference: Option<&'a mut ReferenceContext>,
    features: Option<&'a mut F>,
    evaluator: E,
    locusIterator: Option<ContextIterator<'a>>,
    reads: Box<dyn Iterator<Item = HtsResult<R>> + 'a>,
    intervals: &'a [SimpleInterval],
    position: i32,
    remaining: usize,
    observed: VecDeque<Observed>,
    deferredFailure: Option<Failure>,
    cache: Option<VecDeque<R>>,
}
impl<'a, E: AssemblyRegionEvaluator<F>, F> ActivityProfileStateIterator<'a, E, F> {
    pub fn new<S: MultiIntervalShard>(
        readShard: &'a S,
        readHeader: &SAMFileHeader,
        reference: Option<&'a mut ReferenceContext>,
        features: Option<&'a mut F>,
        evaluator: E,
    ) -> HtsResult<Self>
    where
        &'a S: IntoIterator<Item = &'a SAMRecord>,
    {
        Self::withReads(
            readShard.getIntervals(),
            readShard.into_iter().map(Ok),
            readHeader,
            reference,
            features,
            evaluator,
        )
    }
    pub(crate) fn withReads(
        intervals: &'a [SimpleInterval],
        reads: impl Iterator<Item = HtsResult<&'a SAMRecord>> + 'a,
        readHeader: &SAMFileHeader,
        reference: Option<&'a mut ReferenceContext>,
        features: Option<&'a mut F>,
        evaluator: E,
    ) -> HtsResult<Self> {
        Self::withReadCache(
            intervals, reads, readHeader, reference, features, evaluator, false,
        )
    }
}

impl<'a, E: AssemblyRegionEvaluator<F>, F, R: Deref<Target = SAMRecord> + 'a>
    ActivityProfileStateIterator<'a, E, F, R>
{
    pub(crate) fn withReadCache(
        intervals: &'a [SimpleInterval],
        reads: impl Iterator<Item = HtsResult<R>> + 'a,
        readHeader: &SAMFileHeader,
        reference: Option<&'a mut ReferenceContext>,
        features: Option<&'a mut F>,
        evaluator: E,
        cacheReads: bool,
    ) -> HtsResult<Self> {
        let mut libs = if evaluator.needsActivityReads() {
            ContextIterator::forActivity(readHeader, intervals)
        } else {
            ContextIterator::new(readHeader, Some(intervals), None, false, None)?
        };
        libs.setPileupCache(true);
        let mut result = Self {
            reference,
            features,
            evaluator,
            locusIterator: Some(libs),
            reads: Box::new(reads),
            intervals,
            position: intervals.first().map_or(0, SimpleInterval::getStart),
            remaining: intervals.iter().map(|i| i.size() as usize).sum(),
            observed: VecDeque::new(),
            deferredFailure: None,
            cache: cacheReads.then(VecDeque::new),
        };
        result.advance()?;
        Ok(result)
    }
    pub fn hasNext(&self) -> bool {
        self.remaining != 0
    }
    pub fn remove(&self) -> HtsResult<()> {
        Err(unsupported())
    }
    fn advance(&mut self) -> HtsResult<()> {
        let pending = &mut self.observed;
        while pending.is_empty() {
            if let Some(failure) = self.deferredFailure.take() {
                return Err(failure);
            }
            let Some(iter) = self.locusIterator.as_mut() else {
                break;
            };
            let mut emit = |ctx: crate::locus_walker_context::LocusWalkerContext<'_>| {
                let interval = SimpleInterval::new(Some(ctx.contig), ctx.start, ctx.start)
                    .map_err(|e| Failure(3, e.to_string()))?;
                let elements = ctx.takeAlignmentContext();
                pending.push_back(Observed { interval, elements });
                Ok(())
            };
            if let Some(read) = self.reads.next() {
                let item = read?;
                let read: &SAMRecord = match &mut self.cache {
                    Some(cache) => {
                        cache.push_back(item);
                        cache.back().expect("cached read")
                    }
                    None => &item,
                };
                if !crate::read_walker_native::mapped(read) {
                    // ReadStateManager drains existing read states before comparing
                    // the null contig of the first unmapped read.
                    self.deferredFailure = iter.rejectUnmappedRead(&mut emit).err();
                } else {
                    // The first read of a later alignment start can flush
                    // several earlier loci before SamplePartitioner sees it.
                    self.deferredFailure = iter.addRead(read, &mut emit).err();
                }
            } else {
                self.locusIterator
                    .take()
                    .expect("live iterator")
                    .finish(&mut emit)?;
            }
        }
        Ok(())
    }
    pub(crate) fn readCache(&mut self) -> &mut VecDeque<R> {
        self.cache
            .as_mut()
            .expect("AssemblyRegionIterator enables the read cache")
    }
    pub(crate) fn drainLoci(&mut self) -> HtsResult<()> {
        while self.locusIterator.is_some() || self.deferredFailure.is_some() {
            self.observed.clear();
            self.advance()?;
        }
        self.observed.clear();
        Ok(())
    }
    pub(crate) fn contextSources(&mut self) -> (Option<&mut ReferenceContext>, Option<&mut F>) {
        (self.reference.as_deref_mut(), self.features.as_deref_mut())
    }
    pub fn tryNext(&mut self) -> HtsResult<State> {
        let pileup = self.nextPileup()?;
        let state = self.evaluate(&pileup)?;
        self.releasePileup(pileup.elements);
        Ok(state)
    }

    /// Return the original storage to the same bounded pool as the other
    /// walkers. After the final flush the iterator no longer needs a pool.
    pub(crate) fn releasePileup(&mut self, elements: Vec<PileupElement>) {
        if let Some(iter) = self.locusIterator.as_mut() {
            iter.recyclePileup(elements);
        }
    }
    pub(crate) fn nextPileup(&mut self) -> HtsResult<Observed> {
        let Some(span) = self.intervals.first() else {
            return Err(exhausted());
        };
        let pos = self.position;
        let hit = self.observed.front().is_some_and(|o| {
            o.interval.getStart() == pos && o.interval.getContig() == span.getContig()
        });
        let pileup = if hit {
            self.observed.pop_front().expect("front locus")
        } else {
            Observed {
                interval: SimpleInterval::new(Some(span.getContig()), pos, pos)
                    .map_err(|e| Failure(3, e.to_string()))?,
                elements: Vec::new(),
            }
        };
        if pos == span.getEnd() {
            self.intervals = &self.intervals[1..];
            self.position = self.intervals.first().map_or(0, SimpleInterval::getStart);
        } else {
            self.position += 1;
        }
        self.remaining -= 1;
        // IntervalAlignmentContextIterator advances after matching a locus
        // and before returning it. A deferred read error is visible before
        // the current evaluator runs, but only if another interval remains.
        if hit && self.remaining != 0 {
            self.advance()?;
        }
        Ok(pileup)
    }

    pub(crate) fn evaluate(&mut self, pileup: &Observed) -> HtsResult<State> {
        self.evaluator.isActive(
            AlignmentContext {
                interval: &pileup.interval,
                elements: &pileup.elements,
            },
            self.reference.as_deref_mut(),
            FeatureContext {
                interval: &pileup.interval,
                features: self.features.as_deref_mut(),
            },
        )
    }
}
impl<'a, E: AssemblyRegionEvaluator<F>, F, R: Deref<Target = SAMRecord> + 'a> Iterator
    for ActivityProfileStateIterator<'a, E, F, R>
{
    type Item = HtsResult<State>;
    fn next(&mut self) -> Option<Self::Item> {
        if !self.hasNext() {
            return None;
        }
        let n = self.remaining;
        let result = self.tryNext();
        if self.remaining == n {
            self.remaining = 0;
            self.intervals = &[]
        }
        Some(result)
    }
    fn size_hint(&self) -> (usize, Option<usize>) {
        (0, Some(self.remaining))
    }
}

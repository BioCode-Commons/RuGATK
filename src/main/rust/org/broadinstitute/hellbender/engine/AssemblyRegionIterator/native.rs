//! Ordered per-shard assembly. The alignment stream, lookahead queue and
//! previous-region membership are advanced in the order used by GATK 4.7.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state_iterator::{exhausted, unsupported, ActivityProfileStateIterator},
    alignment_and_reference_context::AlignmentAndReferenceContext,
    assembly_region::{
        AssemblyRegion, ReadBackedAssemblyRegion, RegionAlignmentContext, RegionAlignmentData,
    },
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    assembly_region_evaluator::AssemblyRegionEvaluator,
    assembly_region_walker_context::AssemblyRegionWalkerContext,
    band_pass_activity_profile::{BandPassActivityProfile, DEFAULT_SIGMA, MAX_FILTER_SIZE},
    failure::{Failure, HtsResult},
    multi_interval_shard::MultiIntervalShard,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use std::{collections::VecDeque, ops::Deref, rc::Rc, sync::Arc};

/// A pending region has already resolved its contig in the reads header.
/// Other names can refer to an alias and still require comparing positions.
fn isAfter(
    header: &SAMFileHeader, contig: &str, start: i32, padded: &SimpleInterval,
) -> HtsResult<bool> {
    if contig == padded.getContig() {
        return Ok(start > padded.getEnd());
    }
    let a = header.getSequenceIndex(contig);
    let b = header.getSequenceIndex(padded.getContig());
    if a == -1 || b == -1 {
        return Err(Failure(3, concat!(
            "java.lang.IllegalArgumentException: Can't do comparison because ",
            "Locatables' contigs not found in sequence dictionary"
        ).into()));
    }
    Ok(a > b || a == b && start > padded.getEnd())
}

pub struct AssemblyRegionIterator<'a, E, F = (), R = &'a SAMRecord> {
    readHeader: Arc<SAMFileHeader>,
    assemblyRegionArgs: &'a AssemblyRegionArgumentCollection,
    readyRegion: Option<ReadBackedAssemblyRegion<R>>,
    pendingRegions: VecDeque<AssemblyRegion>,
    locusIterator: ActivityProfileStateIterator<'a, E, F, R>,
    activityProfile: BandPassActivityProfile,
    pendingAlignmentData: Option<VecDeque<RegionAlignmentData>>,
}
impl<'a, E: AssemblyRegionEvaluator<F>, F> AssemblyRegionIterator<'a, E, F> {
    #[allow(clippy::too_many_arguments)]
    pub fn new<S: MultiIntervalShard>(
        shard: &'a S,
        header: Arc<SAMFileHeader>,
        reference: Option<&'a mut ReferenceContext>,
        features: Option<&'a mut F>,
        evaluator: E,
        args: &'a AssemblyRegionArgumentCollection,
        trackPileups: bool,
    ) -> HtsResult<Self>
    where
        &'a S: IntoIterator<Item = &'a SAMRecord>,
    {
        Self::withReads(
            shard.getIntervals(),
            shard.into_iter().map(Ok),
            header,
            reference,
            features,
            evaluator,
            args,
            trackPileups,
        )
    }
    pub fn nextContext(&mut self) -> HtsResult<AssemblyRegionWalkerContext<'a, '_, F>> {
        let (ar, reference, features) = self.nextWithSources()?;
        Ok(AssemblyRegionWalkerContext::new(ar, reference, features))
    }
}

impl<'a, E: AssemblyRegionEvaluator<F>, F, R: Deref<Target = SAMRecord> + Clone + 'a>
    AssemblyRegionIterator<'a, E, F, R>
{
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn withReads(
        intervals: &'a [SimpleInterval],
        reads: impl Iterator<Item = HtsResult<R>> + 'a,
        header: Arc<SAMFileHeader>,
        reference: Option<&'a mut ReferenceContext>,
        features: Option<&'a mut F>,
        evaluator: E,
        args: &'a AssemblyRegionArgumentCollection,
        trackPileups: bool,
    ) -> HtsResult<Self> {
        args.validate()?;
        let activityProfile = BandPassActivityProfile::new(
            args.maxProbPropagationDistance,
            args.activeProbThreshold,
            MAX_FILTER_SIZE,
            DEFAULT_SIGMA,
            header.clone(),
        )?;
        let locusIterator = ActivityProfileStateIterator::withReadCache(
            intervals, reads, &header, reference, features, evaluator, true,
        )?;
        let mut it = Self {
            readHeader: header,
            assemblyRegionArgs: args,
            readyRegion: None,
            pendingRegions: VecDeque::new(),
            locusIterator,
            activityProfile,
            pendingAlignmentData: trackPileups.then(VecDeque::new),
        };
        it.readyRegion = it.loadNextAssemblyRegion(&[])?;
        Ok(it)
    }
    pub fn hasNext(&self) -> bool {
        self.readyRegion.is_some()
    }
    pub fn tryNext(&mut self) -> HtsResult<ReadBackedAssemblyRegion<R>> {
        let current = self.readyRegion.take().ok_or_else(exhausted)?;
        self.readyRegion = self.loadNextAssemblyRegion(current.getReads())?;
        Ok(current)
    }
    /// Single-machine walkers can take ownership of the selected read list
    /// and borrow the same reference and feature caches used for activity.
    /// As in nextContext, fetch lookahead before exposing the current region.
    pub fn nextWithSources(&mut self) -> HtsResult<(
        ReadBackedAssemblyRegion<R>,
        Option<&mut ReferenceContext>,
        Option<&mut F>,
    )> {
        let ar = self.tryNext()?;
        let (reference, features) = self.locusIterator.contextSources();
        Ok((ar, reference, features))
    }
    fn queue(&mut self, force: bool) -> HtsResult<()> {
        let a = self.assemblyRegionArgs;
        self.pendingRegions
            .extend(self.activityProfile.popReadyAssemblyRegions(
                a.assemblyRegionPadding,
                a.minAssemblyRegionSize,
                a.maxAssemblyRegionSize,
                force,
            )?);
        Ok(())
    }
    fn loadNextAssemblyRegion(
        &mut self,
        previous: &[R],
    ) -> HtsResult<Option<ReadBackedAssemblyRegion<R>>> {
        let mut next = None;
        while self.locusIterator.hasNext() {
            // Java consumes IntervalAlignmentContextIterator.next() and its
            // lookahead before flushing a discontinuous activity profile.
            let pileup = self.locusIterator.nextPileup()?;
            let loc = &pileup.interval;
            if let Some(end) = self.activityProfile.getEnd() {
                self.queue(loc.getStart() != end.wrapping_add(1))?;
            }
            let state = self.locusIterator.evaluate(&pileup)?;
            let score = state.getOriginalActiveProb();
            self.activityProfile.add(state)?;
            if let Some(data) = self.pendingAlignmentData.as_mut() {
                let ctx = AlignmentAndReferenceContext::new(
                    RegionAlignmentContext {
                        interval: loc.clone(),
                        elements: pileup.elements,
                    },
                    loc.clone(),
                );
                ctx.setActivityScore(score);
                data.push_back(Rc::new(ctx));
            } else {
                self.locusIterator.releasePileup(pileup.elements);
            }
            if let Some(head) = self.pendingRegions.front() {
                if isAfter(&self.readHeader, loc.getContig(), loc.getStart(), head.getPaddedSpan())? {
                    next = self.pendingRegions.pop_front();
                    break;
                }
            }
        }
        if !self.locusIterator.hasNext() {
            self.locusIterator.drainLoci()?;
            if !self.activityProfile.isEmpty() {
                self.queue(true)?;
            }
            if next.is_none() {
                next = self.pendingRegions.pop_front();
            }
        }
        let Some(region) = next else { return Ok(None) };
        let mut result = ReadBackedAssemblyRegion::new(region);
        self.fillNextAssemblyRegionWithReads(&mut result, previous)?;
        self.fillNextAssemblyRegionWithPileupData(&mut result);
        Ok(Some(result))
    }
    fn fillNextAssemblyRegionWithReads(
        &mut self,
        region: &mut ReadBackedAssemblyRegion<R>,
        previous: &[R],
    ) -> HtsResult<()> {
        let overlaps = |read: &SAMRecord, span: &SimpleInterval| -> HtsResult<bool> {
            Ok(span.getContig() == read.getReferenceName()
                && read.getAlignmentStart() <= span.getEnd()
                && read
                    .getAlignmentEnd()
                    .map_err(|e| Failure(3, e.to_string()))?
                    >= span.getStart())
        };
        for read in previous {
            if overlaps(read, region.getPaddedSpan())? {
                // Borrowed partitions copy a pointer. Owned streams share
                // the original record only for a read spanning both regions.
                region.addOverlapping(R::clone(read))?;
            }
        }
        let cache = self.locusIterator.readCache();
        while let Some(read) = cache.front() {
            let span = region.getPaddedSpan();
            if isAfter(&self.readHeader, read.getReferenceName(), read.getAlignmentStart(), span)? {
                break;
            }
            let read = cache.pop_front().expect("cached read");
            if overlaps(&read, span)? {
                region.addOverlapping(read)?;
            }
        }
        Ok(())
    }
    fn fillNextAssemblyRegionWithPileupData(&mut self, region: &mut ReadBackedAssemblyRegion<R>) {
        let Some(data) = self.pendingAlignmentData.as_mut() else {
            return;
        };
        let span = region.getSpan();
        while data.front().is_some_and(|x| {
            let p = x.getReferenceContext();
            p.getContig() != span.getContig() || p.getStart() < span.getStart()
        }) {
            data.pop_front();
        }
        let n = data
            .iter()
            .take_while(|x| {
                let p = x.getReferenceContext();
                p.getContig() != span.getContig() || p.getStart() <= span.getEnd()
            })
            .count();
        region.addAllAlignmentData(data.iter().take(n).map(Rc::clone));
    }
    pub fn remove(&self) -> HtsResult<()> {
        Err(unsupported())
    }
}
impl<'a, E: AssemblyRegionEvaluator<F>, F, R: Deref<Target = SAMRecord> + Clone + 'a> Iterator
    for AssemblyRegionIterator<'a, E, F, R>
{
    type Item = HtsResult<ReadBackedAssemblyRegion<R>>;
    fn next(&mut self) -> Option<Self::Item> {
        self.hasNext().then(|| self.tryNext())
    }
}

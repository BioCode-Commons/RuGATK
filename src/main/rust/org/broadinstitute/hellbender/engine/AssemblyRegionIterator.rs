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
    assembly_region_walker_context::ReadBackedAssemblyRegionWalkerContext,
    band_pass_activity_profile::{BandPassActivityProfile, DEFAULT_SIGMA, MAX_FILTER_SIZE},
    failure::{Failure, HtsResult},
    multi_interval_shard::MultiIntervalShard,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use std::{borrow::Borrow, collections::VecDeque, rc::Rc, sync::Arc};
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
    /// Read the source lazily. Shared handles preserve record identity across
    /// the lookahead queue and overlapping regions; no whole-contig collection
    /// or SAMRecord cloning is required.
    #[allow(clippy::too_many_arguments)]
    pub fn fromOwnedReads(
        intervals: &'a [SimpleInterval],
        reads: impl Iterator<Item = HtsResult<SAMRecord>> + 'a,
        header: Arc<SAMFileHeader>,
        reference: Option<&'a mut ReferenceContext>,
        features: Option<&'a mut F>,
        evaluator: E,
        args: &'a AssemblyRegionArgumentCollection,
        trackPileups: bool,
    ) -> HtsResult<AssemblyRegionIterator<'a, E, F, Rc<SAMRecord>>> {
        AssemblyRegionIterator::withReads(
            intervals, reads.map(|read| read.map(Rc::new)), header,
            reference, features, evaluator, args, trackPileups,
        )
    }

    /// A positional downsampler already owns shared records. Preserve those
    /// handles directly instead of cloning or wrapping the SAM objects again.
    #[allow(clippy::too_many_arguments)]
    pub fn fromSharedReads(
        intervals: &'a [SimpleInterval],
        reads: impl Iterator<Item = HtsResult<Rc<SAMRecord>>> + 'a,
        header: Arc<SAMFileHeader>,
        reference: Option<&'a mut ReferenceContext>,
        features: Option<&'a mut F>,
        evaluator: E,
        args: &'a AssemblyRegionArgumentCollection,
        trackPileups: bool,
    ) -> HtsResult<AssemblyRegionIterator<'a, E, F, Rc<SAMRecord>>> {
        AssemblyRegionIterator::withReads(
            intervals, reads, header, reference, features, evaluator, args, trackPileups,
        )
    }
}
impl<'a, E: AssemblyRegionEvaluator<F>, F, R: Borrow<SAMRecord> + Clone + 'a>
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
    pub fn nextContext(&mut self) -> HtsResult<ReadBackedAssemblyRegionWalkerContext<'_, F, R>> {
        let ar = self.tryNext()?;
        let (reference, features) = self.locusIterator.contextSources();
        Ok(ReadBackedAssemblyRegionWalkerContext::new(ar, reference, features))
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
            if let Some(end) = self.activityProfile.getEnd() {
                self.queue(self.locusIterator.nextPosition() != end.wrapping_add(1))?;
            }
            let (state, pileup) = self.locusIterator.nextWithPileup()?;
            let loc = state.getLoc();
            let after = self.pendingRegions.front().is_some_and(|r| {
                let a = self.readHeader.getSequenceIndex(loc.getContig());
                let b = self
                    .readHeader
                    .getSequenceIndex(r.getPaddedSpan().getContig());
                a > b || a == b && loc.getStart() > r.getPaddedSpan().getEnd()
            });
            if let Some(data) = self.pendingAlignmentData.as_mut() {
                let ctx = AlignmentAndReferenceContext::new(
                    RegionAlignmentContext {
                        interval: loc.clone(),
                        elements: pileup,
                    },
                    loc.clone(),
                );
                ctx.setActivityScore(state.getOriginalActiveProb());
                data.push_back(Rc::new(ctx));
            } else {
                self.locusIterator.recyclePileup(pileup);
            }
            self.activityProfile.add(state)?;
            if after {
                next = self.pendingRegions.pop_front();
                break;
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
            if overlaps(read.borrow(), region.getPaddedSpan())? {
                region.add(read.clone())?;
            }
        }
        let cache = self.locusIterator.readCache();
        let index = self
            .readHeader
            .getSequenceIndex(region.getPaddedSpan().getContig());
        while let Some(record) = cache.front() {
            let read = record.borrow();
            let span = region.getPaddedSpan();
            let ri = self.readHeader.getSequenceIndex(read.getReferenceName());
            if ri > index || ri == index && read.getAlignmentStart() > span.getEnd() {
                break;
            }
            let record = cache.pop_front().expect("observed cached read");
            if overlaps(record.borrow(), span)? {
                region.add(record)?;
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
impl<'a, E: AssemblyRegionEvaluator<F>, F, R: Borrow<SAMRecord> + Clone + 'a> Iterator for AssemblyRegionIterator<'a, E, F, R> {
    type Item = HtsResult<ReadBackedAssemblyRegion<R>>;
    fn next(&mut self) -> Option<Self::Item> {
        self.hasNext().then(|| self.tryNext())
    }
}

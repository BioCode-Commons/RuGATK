//! Emit a region only after its padded span has passed. Exactly one region
//! is prefetched, including during construction.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state::{invalid, ActivityProfileState as State},
    activity_profile_state_iterator::{exhausted, unsupported},
    assembly_region::AssemblyRegion,
    band_pass_activity_profile::{BandPassActivityProfile, DEFAULT_SIGMA, MAX_FILTER_SIZE},
    failure::HtsResult,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
use std::{collections::VecDeque, sync::Arc};

/// Each contig owns a separate band-pass filter. Spark may supply several
/// disjoint chunks before a contig ends, so a chunk boundary never flushes it.
pub(crate) struct ActivityRegionBuffer {
    readHeader: Arc<SAMFileHeader>,
    minRegionSize: i32,
    maxRegionSize: i32,
    assemblyRegionPadding: i32,
    pendingRegions: VecDeque<AssemblyRegion>,
    activityProfile: BandPassActivityProfile,
}
impl ActivityRegionBuffer {
    pub(crate) fn new(
        readHeader: Arc<SAMFileHeader>,
        minRegionSize: i32,
        maxRegionSize: i32,
        assemblyRegionPadding: i32,
        activeProbThreshold: f64,
        maxProbPropagationDistance: i32,
    ) -> HtsResult<Self> {
        if minRegionSize < 1 {
            return Err(invalid("minRegionSize must be >= 1"));
        }
        if maxRegionSize < 1 {
            return Err(invalid("maxRegionSize must be >= 1"));
        }
        if minRegionSize > maxRegionSize {
            return Err(invalid("minRegionSize must be <= maxRegionSize"));
        }
        if assemblyRegionPadding < 0 {
            return Err(invalid("assemblyRegionPadding must be >= 0"));
        }
        if !(activeProbThreshold >= 0.0) {
            return Err(invalid("activeProbThreshold must be >= 0.0"));
        }
        if maxProbPropagationDistance < 0 {
            return Err(invalid("maxProbPropagationDistance must be >= 0"));
        }
        let activityProfile = BandPassActivityProfile::new(
            maxProbPropagationDistance,
            activeProbThreshold,
            MAX_FILTER_SIZE,
            DEFAULT_SIGMA,
            Arc::clone(&readHeader),
        )?;
        Ok(Self {
            readHeader,
            minRegionSize,
            maxRegionSize,
            assemblyRegionPadding,
            pendingRegions: VecDeque::new(),
            activityProfile,
        })
    }
    fn queue(&mut self, force: bool) -> HtsResult<()> {
        self.pendingRegions
            .extend(self.activityProfile.popReadyAssemblyRegions(
                self.assemblyRegionPadding,
                self.minRegionSize,
                self.maxRegionSize,
                force,
            )?);
        Ok(())
    }
    fn isAfter(&self, first: &SimpleInterval, second: &SimpleInterval) -> bool {
        let (a, b) = (first.getContig(), second.getContig());
        if a == b {
            return first.getStart() > second.getEnd();
        }
        // Distinct names can be aliases for the same dictionary entry.
        let i = self.readHeader.getSequenceIndex(a);
        let j = self.readHeader.getSequenceIndex(b);
        i > j || i == j && first.getStart() > second.getEnd()
    }
    pub(crate) fn accept(&mut self, state: State) -> HtsResult<Option<AssemblyRegion>> {
        let loc = state.getLoc();
        if let Some(end) = self.activityProfile.getEnd() {
            self.queue(loc.getStart() != end.wrapping_add(1))?;
        }
        let after = self
            .pendingRegions
            .front()
            .is_some_and(|r| self.isAfter(loc, r.getPaddedSpan()));
        self.activityProfile.add(state)?;
        Ok(if after { self.pendingRegions.pop_front() } else { None })
    }
    fn finish(&mut self) -> HtsResult<()> {
        if !self.activityProfile.isEmpty() {
            self.queue(true)?;
        }
        Ok(())
    }
    pub(crate) fn intoPending(mut self) -> HtsResult<VecDeque<AssemblyRegion>> {
        self.finish()?;
        Ok(self.pendingRegions)
    }
}

pub struct AssemblyRegionFromActivityProfileStateIterator<I> {
    regions: ActivityRegionBuffer,
    readyRegion: Option<AssemblyRegion>,
    activityProfileStateIterator: I,
    exhausted: bool,
}
impl<I: Iterator<Item = HtsResult<State>>> AssemblyRegionFromActivityProfileStateIterator<I> {
    pub fn new(
        activityProfileStateIterator: I,
        readHeader: Arc<SAMFileHeader>,
        minRegionSize: i32,
        maxRegionSize: i32,
        assemblyRegionPadding: i32,
        activeProbThreshold: f64,
        maxProbPropagationDistance: i32,
    ) -> HtsResult<Self> {
        let mut iter = Self {
            regions: ActivityRegionBuffer::new(
                readHeader, minRegionSize, maxRegionSize, assemblyRegionPadding,
                activeProbThreshold, maxProbPropagationDistance,
            )?,
            readyRegion: None,
            activityProfileStateIterator,
            exhausted: false,
        };
        iter.readyRegion = iter.loadNextAssemblyRegion()?;
        Ok(iter)
    }
    pub fn hasNext(&self) -> bool {
        self.readyRegion.is_some()
    }
    pub fn tryNext(&mut self) -> HtsResult<AssemblyRegion> {
        let current = self.readyRegion.take().ok_or_else(exhausted)?;
        self.readyRegion = self.loadNextAssemblyRegion()?;
        Ok(current)
    }
    fn loadNextAssemblyRegion(&mut self) -> HtsResult<Option<AssemblyRegion>> {
        let mut nextRegion = None;
        while !self.exhausted {
            let Some(state) = self.activityProfileStateIterator.next() else {
                self.exhausted = true;
                break;
            };
            nextRegion = self.regions.accept(state?)?;
            if nextRegion.is_some() {
                self.exhausted = self.activityProfileStateIterator.size_hint().1 == Some(0);
                break;
            }
        }
        if self.exhausted {
            self.regions.finish()?;
            if nextRegion.is_none() {
                nextRegion = self.regions.pendingRegions.pop_front();
            }
        }
        Ok(nextRegion)
    }
    pub fn remove(&self) -> HtsResult<()> {
        Err(unsupported())
    }
}
impl<I: Iterator<Item = HtsResult<State>>> Iterator
    for AssemblyRegionFromActivityProfileStateIterator<I>
{
    type Item = HtsResult<AssemblyRegion>;
    fn next(&mut self) -> Option<Self::Item> {
        self.hasNext().then(|| self.tryNext())
    }
}

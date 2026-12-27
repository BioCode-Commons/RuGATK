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
pub struct AssemblyRegionFromActivityProfileStateIterator<I> {
    readHeader: Arc<SAMFileHeader>,
    minRegionSize: i32,
    maxRegionSize: i32,
    assemblyRegionPadding: i32,
    readyRegion: Option<AssemblyRegion>,
    pendingRegions: VecDeque<AssemblyRegion>,
    activityProfileStateIterator: I,
    activityProfile: BandPassActivityProfile,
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
        let mut iter = Self {
            readHeader,
            minRegionSize,
            maxRegionSize,
            assemblyRegionPadding,
            readyRegion: None,
            pendingRegions: VecDeque::new(),
            activityProfileStateIterator,
            activityProfile,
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
        let a = self.readHeader.getSequenceIndex(first.getContig());
        let b = self.readHeader.getSequenceIndex(second.getContig());
        a > b || a == b && first.getStart() > second.getEnd()
    }
    fn loadNextAssemblyRegion(&mut self) -> HtsResult<Option<AssemblyRegion>> {
        let mut nextRegion = None;
        while !self.exhausted {
            let Some(state) = self.activityProfileStateIterator.next() else {
                self.exhausted = true;
                break;
            };
            let state = state?;
            let loc = state.getLoc();
            if let Some(end) = self.activityProfile.getEnd() {
                self.queue(loc.getStart() != end.wrapping_add(1))?;
            }
            let after = self
                .pendingRegions
                .front()
                .is_some_and(|r| self.isAfter(loc, r.getPaddedSpan()));
            self.activityProfile.add(state)?;
            if after {
                nextRegion = self.pendingRegions.pop_front();
                self.exhausted = self.activityProfileStateIterator.size_hint().1 == Some(0);
                break;
            }
        }
        if self.exhausted {
            if !self.activityProfile.isEmpty() {
                self.queue(true)?;
            }
            if nextRegion.is_none() {
                nextRegion = self.pendingRegions.pop_front();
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

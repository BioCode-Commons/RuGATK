//! Sliding activity profile. State offsets are relative to the first unconsumed
//! locus and include probability propagated past the last observed position.
#![allow(non_snake_case)]
#[cfg(not(feature = "htsjdk-jni"))]
use crate::failure::{Failure, HtsResult};
#[cfg(feature = "htsjdk-jni")]
use crate::instance_method::invoke;
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::{Failure, HtsResult};
use crate::{
    activity_profile_state::{invalid, ActivityProfileState as State, Type},
    assembly_region::AssemblyRegion,
    simple_interval::{IntervalError, SimpleInterval},
};
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::collections::VecDeque;
#[cfg(not(feature = "htsjdk-jni"))]
use {ruhtsjdk::htsjdk::samtools::SAMFileHeader, std::sync::Arc};

fn interval(e: IntervalError) -> Failure {
    Failure(3, e.to_string())
}
pub struct ActivityProfile {
    stateList: VecDeque<State>,
    maxProbPropagationDistance: i32,
    activeProbThreshold: f64,
    regionStartLoc: Option<SimpleInterval>,
    regionStopLoc: Option<SimpleInterval>,
    #[cfg(feature = "htsjdk-jni")]
    samHeader: GlobalRef,
    #[cfg(not(feature = "htsjdk-jni"))]
    samHeader: Arc<SAMFileHeader>,
    contigLength: i32,
    pub(crate) kernel: Vec<f64>,
}
impl ActivityProfile {
    pub fn new(
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        maxProbPropagationDistance: i32,
        activeProbThreshold: f64,
        #[cfg(feature = "htsjdk-jni")] header: &JObject,
        #[cfg(not(feature = "htsjdk-jni"))] header: Arc<SAMFileHeader>,
    ) -> HtsResult<Self> {
        Ok(Self {
            stateList: VecDeque::new(),
            maxProbPropagationDistance,
            activeProbThreshold,
            regionStartLoc: None,
            regionStopLoc: None,
            #[cfg(feature = "htsjdk-jni")]
            samHeader: env.new_global_ref(header)?,
            #[cfg(not(feature = "htsjdk-jni"))]
            samHeader: header,
            contigLength: -1,
            kernel: Vec::new(),
        })
    }
    pub fn getMaxProbPropagationDistance(&self) -> i32 {
        self.maxProbPropagationDistance
            .wrapping_add((self.kernel.len() / 2) as i32)
    }
    pub fn size(&self) -> usize {
        self.stateList.len()
    }
    pub fn isEmpty(&self) -> bool {
        self.stateList.is_empty()
    }
    pub fn getSpan(&self) -> HtsResult<Option<SimpleInterval>> {
        if self.isEmpty() {
            return Ok(None);
        }
        let start = self.regionStartLoc.as_ref().expect("nonempty profile");
        let stop = self.regionStopLoc.as_ref().expect("nonempty profile");
        start.spanWith(Some(stop)).map(Some).map_err(interval)
    }
    pub fn getContig(&self) -> Option<&str> {
        self.regionStartLoc.as_ref().map(SimpleInterval::getContig)
    }
    pub fn getEnd(&self) -> Option<i32> {
        self.regionStopLoc.as_ref().map(SimpleInterval::getEnd)
    }
    pub fn getStateList(&self) -> &VecDeque<State> {
        &self.stateList
    }
    pub fn getProbabilitiesAsArray(&self) -> Vec<f64> {
        self.stateList.iter().map(State::isActiveProb).collect()
    }
    fn getLocForOffset(
        &self,
        loc: &SimpleInterval,
        offset: i32,
    ) -> HtsResult<Option<SimpleInterval>> {
        let start = loc.getStart().wrapping_add(offset);
        if start < 1 || start > self.contigLength {
            return Ok(None);
        }
        SimpleInterval::new(self.getContig(), start, start)
            .map(Some)
            .map_err(interval)
    }
    pub fn add(
        &mut self,
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        state: State,
    ) -> HtsResult<()> {
        let loc = state.getLoc();
        if let Some(prev) = &self.regionStopLoc {
            if prev.getStart() != loc.getStart().wrapping_sub(1) {
                return Err(invalid(format!("Bad add call to ActivityProfile: loc {loc} not immediately after last loc {prev}")));
            }
            self.regionStopLoc = Some(loc.clone());
        } else {
            self.regionStartLoc = Some(loc.clone());
            self.regionStopLoc = Some(loc.clone());
            #[cfg(feature = "htsjdk-jni")]
            {
                let key = env.new_string(loc.getContig())?;
                let key = env.auto_local(key);
                let seq = invoke!(
                    env,
                    self.samHeader.as_obj(),
                    "getSequence",
                    "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[(&*key).into()]
                )?
                .l()?;
                let seq = env.auto_local(seq);
                if seq.is_null() {
                    return Err(Failure(3,r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.SAMSequenceRecord.getSequenceLength()" because the return value of "htsjdk.samtools.SAMFileHeader.getSequence(String)" is null"#.into()));
                }
                self.contigLength = invoke!(env, &*seq, "getSequenceLength", "()I", &[])?.i()?;
            }
            #[cfg(not(feature = "htsjdk-jni"))]
            {
                self.contigLength=self.samHeader.getSequence(loc.getContig()).ok_or_else(||Failure(3,r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.SAMSequenceRecord.getSequenceLength()" because the return value of "htsjdk.samtools.SAMFileHeader.getSequence(String)" is null"#.into()))?.getSequenceLength();
            }
        }
        self.processState(
            #[cfg(feature = "htsjdk-jni")]
            env,
            state,
        )
    }
    fn processState(
        &mut self,
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        state: State,
    ) -> HtsResult<()> {
        let clips = state.getResultState() == Type::HighQualitySoftClips;
        let distance = if clips {
            let n=state.getResultValue().ok_or_else(||Failure(3,r#"java.lang.NullPointerException: Cannot invoke "java.lang.Number.intValue()" because the return value of "org.broadinstitute.hellbender.utils.activityprofile.ActivityProfileState.getResultValue()" is null"#.into()))?;
            (n as i32).min(self.getMaxProbPropagationDistance())
        } else {
            0
        };
        let p = state.isActiveProb();
        if !clips && (self.kernel.is_empty() || p <= 0.0 || p.is_nan()) {
            return self.incorporateSingleState(
                #[cfg(feature = "htsjdk-jni")]
                env,
                state,
            );
        }
        for i in distance.wrapping_neg()..=distance {
            let loc = if clips {
                let Some(x) = self.getLocForOffset(state.getLoc(), i)? else {
                    continue;
                };
                x
            } else {
                state.getLoc().clone()
            };
            if self.kernel.is_empty() {
                self.incorporateSingleState(
                    #[cfg(feature = "htsjdk-jni")]
                    env,
                    State::new(loc, p)?,
                )?;
            } else if p > 0.0 {
                // BandPassActivityProfile uses the original input locus for every
                // super-state. Repeated additions must preserve their rounding order.
                let radius = (self.kernel.len() / 2) as i32;
                for j in -radius..=radius {
                    let prob = p * self.kernel[(j + radius) as usize];
                    if let Some(center) = self.getLocForOffset(state.getLoc(), j)? {
                        self.incorporateSingleState(
                            #[cfg(feature = "htsjdk-jni")]
                            env,
                            State::new(center, prob)?,
                        )?;
                    }
                }
            } else {
                self.incorporateSingleState(
                    #[cfg(feature = "htsjdk-jni")]
                    env,
                    state.clone(),
                )?;
            }
        }
        Ok(())
    }
    fn incorporateSingleState(
        &mut self,
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        state: State,
    ) -> HtsResult<()> {
        let pos = state.getOffset(self.regionStartLoc.as_ref().expect("profile started"));
        if pos < 0 {
            return Ok(());
        }
        let i = pos as usize;
        if i > self.size() {
            return Err(invalid(format!(
                "Must add state contiguous to existing states: adding {}",
                state.toString(
                    #[cfg(feature = "htsjdk-jni")]
                    env
                )?
            )));
        }
        if let Some(existing) = self.stateList.get_mut(i) {
            existing.setIsActiveProb(existing.isActiveProb() + state.isActiveProb())
        } else {
            self.stateList.push_back(state)
        }
        Ok(())
    }
    pub fn popReadyAssemblyRegions(
        &mut self,
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        extension: i32,
        min: i32,
        max: i32,
        force: bool,
    ) -> HtsResult<Vec<AssemblyRegion>> {
        self.popReadyAssemblyRegionsWithContexts(
            #[cfg(feature = "htsjdk-jni")]
            env,
            extension,
            min,
            max,
            force,
        )
    }
    pub fn popReadyAssemblyRegionsWithContexts<A, R>(
        &mut self,
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        extension: i32,
        min: i32,
        max: i32,
        force: bool,
    ) -> HtsResult<Vec<AssemblyRegion<A, R>>> {
        if extension < 0 {
            return Err(invalid(format!(
                "assemblyRegionExtension must be >= 0 but got {extension}"
            )));
        }
        if min <= 0 {
            return Err(invalid(format!("minRegionSize must be >= 1 but got {min}")));
        }
        if max <= 0 {
            return Err(invalid(format!("maxRegionSize must be >= 1 but got {max}")));
        }
        let mut regions = Vec::new();
        while let Some(region) = self.popNextReadyAssemblyRegion(
            #[cfg(feature = "htsjdk-jni")]
            env,
            extension,
            min,
            max,
            force,
        )? {
            regions.push(region)
        }
        Ok(regions)
    }
    fn popNextReadyAssemblyRegion<A, R>(
        &mut self,
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        extension: i32,
        min: i32,
        max: i32,
        force: bool,
    ) -> HtsResult<Option<AssemblyRegion<A, R>>> {
        if self.isEmpty() {
            return Ok(None);
        }
        if force {
            let n = self.getSpan()?.expect("nonempty profile").size() as usize;
            if n > self.size() {
                return Err(invalid(format!(
                    "fromIndex({n}) > toIndex({})",
                    self.size()
                )));
            }
            self.stateList.truncate(n);
        }
        let active = self.getProb(0) > self.activeProbThreshold;
        let Some(offset) = self.findEndOfRegion(active, min, max, force)? else {
            return Ok(None);
        };
        let first = self.stateList[0].getLoc();
        let loc = SimpleInterval::new(
            Some(first.getContig()),
            first.getStart(),
            first.getStart().wrapping_add(offset as i32),
        )
        .map_err(interval)?;
        self.stateList.drain(..=offset);
        self.regionStartLoc = self.stateList.front().map(|s| s.getLoc().clone());
        if self.isEmpty() {
            self.regionStopLoc = None
        }
        #[cfg(feature = "htsjdk-jni")]
        {
            AssemblyRegion::newWithContexts(env, loc, active, extension, self.samHeader.as_obj())
                .map(Some)
        }
        #[cfg(not(feature = "htsjdk-jni"))]
        {
            AssemblyRegion::newWithContexts(loc, active, extension, Arc::clone(&self.samHeader))
                .map(Some)
        }
    }
    fn findEndOfRegion(
        &self,
        active: bool,
        min: i32,
        max: i32,
        force: bool,
    ) -> HtsResult<Option<usize>> {
        if !force && (self.size() as i32) < max.wrapping_add(self.getMaxProbPropagationDistance()) {
            return Ok(None);
        }
        let mut end = self.findFirstActivityBoundary(active, max as usize);
        if active && end == max as usize {
            end = self.findBestCutSite(end, min as usize)?
        }
        Ok(end.checked_sub(1))
    }
    fn findBestCutSite(&self, end: usize, min: usize) -> HtsResult<usize> {
        if end < min {
            return Err(invalid("endOfActiveRegion must be >= minRegionSize"));
        }
        let mut best = end - 1;
        let mut p = f64::MAX;
        for i in (min - 1..end).rev() {
            let cur = self.getProb(i);
            if cur < p && self.isMinimum(i) {
                best = i;
                p = cur;
            }
        }
        Ok(best + 1)
    }
    fn findFirstActivityBoundary(&self, active: bool, max: usize) -> usize {
        self.stateList
            .iter()
            .take(max)
            .take_while(|s| (s.isActiveProb() > self.activeProbThreshold) == active)
            .count()
    }
    fn getProb(&self, index: usize) -> f64 {
        self.stateList[index].isActiveProb()
    }
    fn isMinimum(&self, i: usize) -> bool {
        i > 0
            && i + 1 < self.size()
            && self.getProb(i) <= self.getProb(i + 1)
            && self.getProb(i) < self.getProb(i - 1)
    }
}
impl std::fmt::Display for ActivityProfile {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let name = |x: &Option<SimpleInterval>| {
            x.as_ref()
                .map_or_else(|| "null".to_string(), ToString::to_string)
        };
        write!(
            f,
            "ActivityProfile{{start={}, stop={}}}",
            name(&self.regionStartLoc),
            name(&self.regionStopLoc)
        )
    }
}

//! Read assignment stage of AssemblyRegionIterator. Region boundaries and the
//! consumption of the shard iterator are driven by the upstream locus traversal.
#![allow(non_snake_case)]
use crate::{
    alignment_and_reference_context::{AlignmentAndReferenceContext, AlignmentData},
    assembly_region::{contig, start, AssemblyRegion},
    instance_method::invoke,
    read_caching_iterator::ReadCachingIterator,
    read_filtering_iterator::ReadIterator,
    reference_types::{dictionary, Failure, HtsResult},
    simple_interval::Locatable,
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::collections::VecDeque;

pub struct AssemblyRegionIterator<I, A = SimpleInterval, R = SimpleInterval> {
    pendingAlignmentData: Option<VecDeque<AlignmentData<A, R>>>,
    previousRegionReads: Vec<GlobalRef>,
    readCachingIterator: ReadCachingIterator<I>,
    readCache: VecDeque<GlobalRef>,
}
impl<I: ReadIterator> AssemblyRegionIterator<I> {
    pub fn fromShard(reads: I) -> Self {
        Self::withPileups(reads, false)
    }
}
impl<I: ReadIterator, A: Locatable, R> AssemblyRegionIterator<I, A, R> {
    pub fn withPileups(reads: I, trackPileups: bool) -> Self {
        Self {
            previousRegionReads: Vec::new(),
            pendingAlignmentData: trackPileups.then(VecDeque::new),
            readCachingIterator: ReadCachingIterator::new(reads),
            readCache: VecDeque::new(),
        }
    }
    pub fn recordAlignmentData(&mut self, pileup: A, reference: R, originalActiveProb: f64) {
        if let Some(pending) = self.pendingAlignmentData.as_mut() {
            let data = AlignmentAndReferenceContext::new(pileup, reference);
            data.setActivityScore(originalActiveProb);
            pending.push_back(std::rc::Rc::new(data));
        }
    }
    pub fn fillNextAssemblyRegionWithPileupData(&mut self, region: &mut AssemblyRegion<A, R>) {
        let Some(pending) = self.pendingAlignmentData.as_mut() else {
            return;
        };
        let span = region.getSpan();
        let matches = |p: &A| p.getContig() == Some(span.getContig());
        while pending.front().is_some_and(|d| {
            let p = d.getAlignmentContext();
            !matches(p) || p.getStart() < span.getStart()
        }) {
            pending.pop_front();
        }
        // The Java queue moves the overlapping prefix out and restores it
        // before returning. Keep its shared objects in place for the next region.
        let count = pending
            .iter()
            .take_while(|d| {
                let p = d.getAlignmentContext();
                !matches(p) || p.getStart() <= span.getEnd()
            })
            .count();
        region.addAllAlignmentData(pending.iter().take(count).cloned());
    }
    pub fn readCachingIterator(&mut self) -> &mut ReadCachingIterator<I> {
        &mut self.readCachingIterator
    }
    // Capture a separate list before returning a region to the caller, just as
    // next() does before loading the subsequent region. Record identity is shared.
    pub fn fillNextAssemblyRegionWithReads(
        &mut self,
        env: &mut JNIEnv,
        region: &mut AssemblyRegion<A, R>,
    ) -> HtsResult<()> {
        for r in &self.previousRegionReads {
            if env.with_local_frame(8, |env| region.overlaps(env, r.as_obj()))? {
                region.add(env, r.clone())?;
            }
        }
        self.readCache
            .extend(self.readCachingIterator.consumeCachedReads());
        let dict = dictionary(env, region.getHeader())?;
        let dict = env.auto_local(dict);
        while let Some(read) = self.readCache.front() {
            if env.with_local_frame(10, |env| {
                isAfter(env, read.as_obj(), region.getPaddedSpan(), &dict)
            })? {
                break;
            }
            let read = self.readCache.pop_front().expect("nonempty read cache");
            if env.with_local_frame(8, |env| region.overlaps(env, read.as_obj()))? {
                region.add(env, read)?;
            }
        }
        self.previousRegionReads = region.getReads();
        Ok(())
    }
}
fn isAfter(
    env: &mut JNIEnv,
    read: &JObject,
    span: &SimpleInterval,
    dict: &JObject,
) -> HtsResult<bool> {
    let name = contig(env, read)?
        .map(|s| env.new_string(s))
        .transpose()?
        .map(JObject::from)
        .unwrap_or_default();
    let first = invoke!(
        env,
        dict,
        "getSequenceIndex",
        "(Ljava/lang/String;)I",
        &[(&name).into()]
    )?
    .i()?;
    let key = env.new_string(span.getContig())?;
    let second = invoke!(
        env,
        dict,
        "getSequenceIndex",
        "(Ljava/lang/String;)I",
        &[(&key).into()]
    )?
    .i()?;
    if first == -1 || second == -1 {
        return Err(Failure(3,"java.lang.IllegalArgumentException: Can't do comparison because Locatables' contigs not found in sequence dictionary".into()));
    }
    Ok(first > second || (first == second && start(env, read)? > span.getEnd()))
}

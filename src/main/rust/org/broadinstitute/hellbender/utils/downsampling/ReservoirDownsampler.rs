//! Reservoir selection for reads sharing an alignment start. Releases the
//! selected reads in slot order, including after random replacement.
#![allow(non_snake_case)]
use crate::{
    downsampler::{Downsampler, DownsamplerStats},
    instance_method::invoke,
    reads_downsampler::{ReadsDownsampler, SamplingRead},
    reference_types::{Failure, HtsResult},
    utils::getRandomGenerator,
};
use jni::JNIEnv;
use std::collections::LinkedList;

/// Retain insertion order up to the first overflow. Only random access needs a Vec.
pub(crate) enum ReservoirItems<R> {
    Linked(LinkedList<R>),
    Array(Vec<R>),
}
impl<R> ReservoirItems<R> {
    fn new(target: i32, sparse: bool) -> Self {
        if sparse {
            Self::Linked(LinkedList::new())
        } else {
            Self::Array(Vec::with_capacity(target as usize))
        }
    }
    fn push(&mut self, read: R) {
        match self {
            Self::Linked(list) => list.push_back(read),
            Self::Array(array) => array.push(read),
        }
    }
    fn first(&self) -> Option<&R> {
        match self {
            Self::Linked(list) => list.front(),
            Self::Array(array) => array.first(),
        }
    }
    pub(crate) fn len(&self) -> usize {
        match self {
            Self::Linked(list) => list.len(),
            Self::Array(array) => array.len(),
        }
    }
    pub(crate) fn is_empty(&self) -> bool {
        self.len() == 0
    }
    fn intoVec(self) -> Vec<R> {
        match self {
            Self::Linked(list) => list.into_iter().collect(),
            Self::Array(array) => array,
        }
    }
}
impl<R> IntoIterator for ReservoirItems<R> {
    type Item = R;
    type IntoIter =
        std::iter::Chain<std::collections::linked_list::IntoIter<R>, std::vec::IntoIter<R>>;
    fn into_iter(self) -> Self::IntoIter {
        let (list, array) = match self {
            Self::Linked(list) => (list, Vec::new()),
            Self::Array(array) => (LinkedList::new(), array),
        };
        list.into_iter().chain(array)
    }
}

// The original random-only API accepts arbitrary items. Only deterministic
// replacement needs a read name, so bind that operation when requested.
type NameHash<R> = fn(&R, &mut JNIEnv) -> HtsResult<i32>;
pub struct ReservoirDownsampler<R> {
    targetSampleSize: i32,
    expectFewOverflows: bool,
    reservoir: ReservoirItems<R>,
    totalReadsSeen: i32,
    endOfInputStream: bool,
    nameHash: Option<NameHash<R>>,
    stats: DownsamplerStats,
}
impl<R> ReservoirDownsampler<R> {
    pub fn new(targetSampleSize: i32) -> HtsResult<Self> {
        Self::withFewOverflows(targetSampleSize, false)
    }
    pub fn withFewOverflows(targetSampleSize: i32, expectFewOverflows: bool) -> HtsResult<Self> {
        if targetSampleSize <= 0 {
            return Err(Failure(3,"java.lang.IllegalArgumentException: Cannot do reservoir downsampling with a sample size <= 0".into()));
        }
        Ok(Self {
            targetSampleSize,
            expectFewOverflows,
            reservoir: ReservoirItems::new(targetSampleSize, expectFewOverflows),
            totalReadsSeen: 0,
            endOfInputStream: false,
            nameHash: None,
            stats: DownsamplerStats::default(),
        })
    }
    pub fn submit(&mut self, env: &mut JNIEnv, newRead: R) -> HtsResult<()> {
        if self.endOfInputStream {
            return Err(Failure(3,"java.lang.IllegalStateException: attempt to submit read after end of input stream has been signaled".into()));
        }
        self.totalReadsSeen = self.totalReadsSeen.wrapping_add(1);
        if self.totalReadsSeen <= self.targetSampleSize {
            self.reservoir.push(newRead);
        } else {
            if let ReservoirItems::Linked(list) = &mut self.reservoir {
                self.reservoir = ReservoirItems::Array(std::mem::take(list).into_iter().collect());
            }
            let ReservoirItems::Array(slots) = &mut self.reservoir else {
                unreachable!()
            };
            let slot = if let Some(hash) = self.nameHash {
                hash(&newRead, env)?.wrapping_abs() % self.totalReadsSeen
            } else {
                let rng = getRandomGenerator(env)?;
                invoke!(env, rng, "nextInt", "(I)I", &[self.totalReadsSeen.into()])?.i()?
            };
            if slot < 0 {
                return Err(Failure(3,format!("java.lang.IndexOutOfBoundsException: Index {slot} out of bounds for length {}",slots.len())));
            }
            if slot < self.targetSampleSize {
                slots[slot as usize] = newRead;
            }
            self.stats.incrementNumberOfDiscardedItems(1);
        }
        Ok(())
    }
    pub fn signalEndOfInput(&mut self) {
        self.endOfInputStream = true;
    }
    pub fn consumeFinalizedItems(&mut self) -> Vec<R> {
        self.consumeStorage().intoVec()
    }
    pub(crate) fn consumeStorage(&mut self) -> ReservoirItems<R> {
        if !self.endOfInputStream {
            return ReservoirItems::Array(Vec::new());
        }
        self.endOfInputStream = false;
        self.totalReadsSeen = 0;
        std::mem::replace(
            &mut self.reservoir,
            ReservoirItems::new(self.targetSampleSize, self.expectFewOverflows),
        )
    }

    pub fn setNonRandomReplacementMode(&mut self, mode: bool)
    where
        R: SamplingRead,
    {
        self.nameHash = if mode { Some(R::nameHash) } else { None };
    }
}
impl<R: SamplingRead> ReadsDownsampler<R> for ReservoirDownsampler<R> {}
impl<R: SamplingRead> Downsampler<R> for ReservoirDownsampler<R> {
    fn submit(&mut self, env: &mut JNIEnv, read: R) -> HtsResult<()> {
        read.nonNull("newRead")?;
        Self::submit(self, env, read)
    }
    fn consumeFinalizedItems(&mut self) -> Vec<R> {
        Self::consumeFinalizedItems(self)
    }
    fn peekFinalized(&self) -> Option<&R> {
        self.reservoir.first().filter(|_| self.endOfInputStream)
    }
    fn peekPending(&self) -> Option<&R> {
        self.reservoir.first().filter(|_| !self.endOfInputStream)
    }
    fn size(&self) -> i32 {
        self.reservoir.len() as i32
    }
    fn stats(&self) -> &DownsamplerStats {
        &self.stats
    }
    fn stats_mut(&mut self) -> &mut DownsamplerStats {
        &mut self.stats
    }
    fn signalEndOfInput(&mut self) {
        Self::signalEndOfInput(self)
    }
    fn clearItems(&mut self) {
        self.reservoir = ReservoirItems::new(self.targetSampleSize, self.expectFewOverflows);
        self.totalReadsSeen = 0;
        self.endOfInputStream = false;
    }
}

//! Per-sample support used in graph pruning.
#![allow(non_snake_case)]
use crate::{base_edge::BaseEdge, kmer::invalid, reference_types::HtsResult};
use std::{
    cmp::Reverse,
    collections::BinaryHeap,
    ops::{Deref, DerefMut},
};
#[derive(Clone)]
pub struct MultiSampleEdge {
    edge: BaseEdge,
    currentSingleSampleMultiplicity: i32,
    singleSampleCapacity: usize,
    singleSampleMultiplicities: SampleSupport,
    referencePathIndexes: Vec<i32>,
}
// With one pruning sample, the priority queue always contains the
// largest support seen so far. Keep that single value inline.
#[derive(Clone)]
enum SampleSupport {
    Base,
    Best(i32),
    Ranked(BinaryHeap<Reverse<i32>>),
}
impl Deref for MultiSampleEdge {
    type Target = BaseEdge;
    fn deref(&self) -> &BaseEdge {
        &self.edge
    }
}
impl DerefMut for MultiSampleEdge {
    fn deref_mut(&mut self) -> &mut BaseEdge {
        &mut self.edge
    }
}
impl MultiSampleEdge {
    pub fn new(isRef: bool, multiplicity: i32, singleSampleCapacity: i32) -> HtsResult<Self> {
        let edge = BaseEdge::new(isRef, multiplicity)?;
        if singleSampleCapacity <= 0 {
            return Err(invalid(format!(
                "singleSampleCapacity must be > 0 but found: {singleSampleCapacity}"
            )));
        }
        let singleSampleMultiplicities = if singleSampleCapacity == 1 {
            SampleSupport::Best(multiplicity)
        } else {
            SampleSupport::Ranked(BinaryHeap::from([Reverse(multiplicity)]))
        };
        Ok(Self {
            edge,
            currentSingleSampleMultiplicity: multiplicity,
            singleSampleCapacity: singleSampleCapacity as usize,
            singleSampleMultiplicities,
            referencePathIndexes: Vec::new(),
        })
    }
    // Edges synthesized during simplification are plain BaseEdges. Their
    // pruning multiplicity follows add(), unlike per-sample queue support.
    pub(crate) fn fromBaseEdge(edge: BaseEdge) -> Self {
        Self {
            edge,
            currentSingleSampleMultiplicity: 0,
            singleSampleCapacity: 0,
            singleSampleMultiplicities: SampleSupport::Base,
            referencePathIndexes: Vec::new(),
        }
    }
    pub fn copy(&self) -> HtsResult<Self> {
        if matches!(self.singleSampleMultiplicities, SampleSupport::Base) {
            return Ok(Self::fromBaseEdge(self.edge.copy()?));
        }

        // The copy starts a new queue with the total support.
        Self::new(
            self.isRef(),
            self.getMultiplicity(),
            self.singleSampleCapacity as i32,
        )
    }
    pub fn flushSingleSampleMultiplicity(&mut self) {
        match &mut self.singleSampleMultiplicities {
            SampleSupport::Base => return,
            SampleSupport::Best(best) => *best = (*best).max(self.currentSingleSampleMultiplicity),
            SampleSupport::Ranked(queue) => {
                queue.push(Reverse(self.currentSingleSampleMultiplicity));
                if queue.len() > self.singleSampleCapacity {
                    queue.pop();
                }
            }
        }
        self.currentSingleSampleMultiplicity = 0;
    }
    pub fn incMultiplicity(&mut self, incr: i32) -> HtsResult<()> {
        self.edge.incMultiplicity(incr)?;
        self.currentSingleSampleMultiplicity =
            self.currentSingleSampleMultiplicity.wrapping_add(incr);
        Ok(())
    }
    pub fn getPruningMultiplicity(&self) -> i32 {
        match &self.singleSampleMultiplicities {
            SampleSupport::Base => self.edge.getPruningMultiplicity(),
            SampleSupport::Best(best) => *best,
            SampleSupport::Ranked(queue) => queue.peek().expect("initial support").0,
        }
    }
    pub fn getDotLabel(&self) -> String {
        if matches!(self.singleSampleMultiplicities, SampleSupport::Base) {
            return self.edge.getDotLabel();
        }
        format!(
            "{}/{}",
            self.edge.getDotLabel(),
            self.getPruningMultiplicity()
        )
    }
    pub fn addReferenceIndex(&mut self, i: i32) {
        self.referencePathIndexes.push(i)
    }
    pub fn getReferencePathIndexes(&self) -> &[i32] {
        &self.referencePathIndexes
    }
}
impl std::fmt::Display for MultiSampleEdge {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        self.edge.fmt(f)
    }
}

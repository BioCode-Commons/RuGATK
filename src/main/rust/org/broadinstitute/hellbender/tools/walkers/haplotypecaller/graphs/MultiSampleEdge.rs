//! Per-sample support used in graph pruning.
#![allow(non_snake_case)]
use crate::{base_edge::BaseEdge, kmer::invalid, reference_types::HtsResult};
use std::{
    cmp::Reverse,
    collections::BinaryHeap,
    ops::{Deref, DerefMut},
};
pub struct MultiSampleEdge {
    edge: BaseEdge,
    currentSingleSampleMultiplicity: i32,
    singleSampleCapacity: usize,
    singleSampleMultiplicities: BinaryHeap<Reverse<i32>>,
    referencePathIndexes: Vec<i32>,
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
        let mut singleSampleMultiplicities = BinaryHeap::new();
        singleSampleMultiplicities.push(Reverse(multiplicity));
        Ok(Self {
            edge,
            currentSingleSampleMultiplicity: multiplicity,
            singleSampleCapacity: singleSampleCapacity as usize,
            singleSampleMultiplicities,
            referencePathIndexes: Vec::new(),
        })
    }
    pub fn copy(&self) -> HtsResult<Self> {
        // The copy starts a new queue with the total support.
        Self::new(
            self.isRef(),
            self.getMultiplicity(),
            self.singleSampleCapacity as i32,
        )
    }
    pub fn flushSingleSampleMultiplicity(&mut self) {
        self.singleSampleMultiplicities
            .push(Reverse(self.currentSingleSampleMultiplicity));
        if self.singleSampleMultiplicities.len() > self.singleSampleCapacity {
            self.singleSampleMultiplicities.pop();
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
        self.singleSampleMultiplicities
            .peek()
            .expect("initial support")
            .0
    }
    pub fn getDotLabel(&self) -> String {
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

//! Shared pileup data retain the original activity score even when an activity
//! profile later smooths the probability at this locus.
#![allow(non_snake_case)]
use std::{cell::Cell, rc::Rc};

pub type AlignmentData<A, R> = Rc<AlignmentAndReferenceContext<A, R>>;

pub struct AlignmentAndReferenceContext<A, R> {
    alignmentContext: A,
    referenceContext: R,
    activityScore: Cell<f64>,
}
impl<A, R> AlignmentAndReferenceContext<A, R> {
    pub fn new(alignmentContext: A, referenceContext: R) -> Self {
        Self {
            alignmentContext,
            referenceContext,
            activityScore: Cell::new(0.0),
        }
    }
    pub fn getAlignmentContext(&self) -> &A {
        &self.alignmentContext
    }
    pub fn getReferenceContext(&self) -> &R {
        &self.referenceContext
    }
    pub fn getActivityScore(&self) -> f64 {
        self.activityScore.get()
    }
    pub fn setActivityScore(&self, activityScore: f64) {
        self.activityScore.set(activityScore)
    }
}

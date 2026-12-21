//! Flow alignment settings extend the shared flow read settings.
#![allow(non_snake_case)]

use crate::flow_based_argument_collection::FlowBasedArgumentCollection;
use std::ops::{Deref, DerefMut};

pub const FLOW_LIKELIHOOD_PARALLEL_THREADS_LONG_NAME: &str = "flow-likelihood-parallel-threads";
pub const FLOW_LIKELIHOOD_OPTIMIZED_COMP_LONG_NAME: &str = "flow-likelihood-optimized-comp";
pub const TRIM_TO_HAPLOTYPE_LONG_NAME: &str = "trim-to-haplotype";
pub const EXACT_MATCHING_LONG_NAME: &str = "exact-matching";

#[derive(Clone)]
pub struct FlowBasedAlignmentArgumentCollection {
    pub base: FlowBasedArgumentCollection,
    pub flowLikelihoodParallelThreads: i32,
    pub flowLikelihoodOptimizedComp: bool,
    pub trimToHaplotype: bool,
    pub exactMatching: bool,
}

impl Default for FlowBasedAlignmentArgumentCollection {
    fn default() -> Self {
        Self {
            base: FlowBasedArgumentCollection::default(),
            flowLikelihoodParallelThreads: 0,
            flowLikelihoodOptimizedComp: false,
            trimToHaplotype: true,
            exactMatching: false,
        }
    }
}

impl Deref for FlowBasedAlignmentArgumentCollection {
    type Target = FlowBasedArgumentCollection;

    fn deref(&self) -> &Self::Target {
        &self.base
    }
}

impl DerefMut for FlowBasedAlignmentArgumentCollection {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

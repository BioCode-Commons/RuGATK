#![allow(non_snake_case)]
use crate::{artifact_state::ArtifactState, f1r2_filter_constants::NUM_STATES};

#[derive(Clone)]
pub struct ArtifactPrior {
    pub referenceContext: String,
    pub pi: [f64; NUM_STATES],
    pub numExamples: i32,
    pub numAltExamples: i32,
}

/// The state-specific Java overload. Keep the existing zero-argument getPi API.
pub trait StatePrior {
    fn getPi(&self, state: ArtifactState) -> f64;
}

impl StatePrior for ArtifactPrior {
    fn getPi(&self, state: ArtifactState) -> f64 {
        self.getPi()[state.ordinal()]
    }
}

impl ArtifactPrior {
    pub fn new(
        referenceContext: String,
        pi: [f64; NUM_STATES],
        numExamples: i32,
        numAltExamples: i32,
    ) -> Self {
        Self {
            referenceContext,
            pi,
            numExamples,
            numAltExamples,
        }
    }
    pub fn getPi(&self) -> &[f64; NUM_STATES] {
        &self.pi
    }
    pub fn getReferenceContext(&self) -> &str {
        &self.referenceContext
    }
    pub fn getNumExamples(&self) -> i32 {
        self.numExamples
    }
    pub fn getNumAltExamples(&self) -> i32 {
        self.numAltExamples
    }
}

pub(crate) const COLUMNS: &[&str; NUM_STATES + 4] = &[
    "context",
    "rev_comp",
    "f1r2_a",
    "f1r2_c",
    "f1r2_g",
    "f1r2_t",
    "f2r1_a",
    "f2r1_c",
    "f2r1_g",
    "f2r1_t",
    "hom_ref",
    "germline_het",
    "somatic_het",
    "hom_var",
    "num_examples",
    "num_alt_examples",
];

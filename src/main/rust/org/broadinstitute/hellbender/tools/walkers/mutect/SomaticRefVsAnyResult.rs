//! Somatic reference confidence for one sample, with log odds per alternate allele.
#![allow(non_snake_case)]
use crate::{
    per_allele_collection::{PerAlleleCollection, Type},
    reference_confidence_result::ReferenceConfidenceResult,
};

pub struct SomaticRefVsAnyResult {
    pub counts: ReferenceConfidenceResult,
    pub lods: PerAlleleCollection<f64>,
}
impl SomaticRefVsAnyResult {
    pub fn new() -> Self {
        Self {
            counts: ReferenceConfidenceResult::default(),
            lods: PerAlleleCollection::new(Type::ALT_ONLY),
        }
    }
    pub fn getDP(&self) -> i32 {
        self.counts.getDP()
    }
    pub fn getAD(&self) -> [i32; 2] {
        self.counts.getAD()
    }
}
impl Default for SomaticRefVsAnyResult {
    fn default() -> Self {
        Self::new()
    }
}

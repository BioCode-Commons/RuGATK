//! Mutable likelihoods for observing between zero and ploidy alternate copies.
#![allow(non_snake_case)]
use crate::reference_confidence_result::ReferenceConfidenceResult;
pub struct RefVsAnyResult {
    pub counts: ReferenceConfidenceResult,
    pub genotypeLikelihoods: Vec<f64>,
    pub finalPhredScaledGenotypeLikelihoods: Vec<i32>,
}
impl RefVsAnyResult {
    pub fn new(capacity: i32) -> Result<Self, &'static str> {
        if capacity < 0 {
            return Err("likelihood capacity is negative");
        }
        Ok(Self {
            counts: ReferenceConfidenceResult::default(),
            genotypeLikelihoods: vec![0.0; capacity as usize],
            finalPhredScaledGenotypeLikelihoods: vec![0; capacity as usize],
        })
    }
    pub fn getGenotypeLikelihoodsCappedByHomRefLikelihood(&self) -> Vec<f64> {
        self.genotypeLikelihoods
            .iter()
            .map(|&x| {
                let hom = self.genotypeLikelihoods[0];
                if x.is_nan() || x < hom || (x == 0.0 && hom == 0.0 && x.is_sign_negative()) {
                    x
                } else {
                    hom
                }
            })
            .collect()
    }
}

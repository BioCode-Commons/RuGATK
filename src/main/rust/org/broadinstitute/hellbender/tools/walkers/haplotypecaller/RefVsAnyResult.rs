//! Mutable likelihoods for observing between zero and ploidy alternate copies.
#![allow(non_snake_case)]
use crate::reference_confidence_result::ReferenceConfidenceResult;
pub struct RefVsAnyResult {
    pub counts: ReferenceConfidenceResult,
    pub genotypeLikelihoods: Vec<f64>,
    pub finalPhredScaledGenotypeLikelihoods: Vec<i32>,
}
impl RefVsAnyResult {
    pub(crate) fn checkedCapacity(capacity: i32) -> Result<usize, &'static str> {
        usize::try_from(capacity).map_err(|_| "likelihood capacity is negative")
    }
    pub fn new(capacity: i32) -> Result<Self, &'static str> {
        let capacity = Self::checkedCapacity(capacity)?;
        Ok(Self {
            counts: ReferenceConfidenceResult::default(),
            genotypeLikelihoods: vec![0.0; capacity],
            finalPhredScaledGenotypeLikelihoods: vec![0; capacity],
        })
    }
    // Math.min(x, hom) preserves the first NaN and prefers negative zero.
    fn capByHomRef(x: f64, hom: f64) -> f64 {
        if x.is_nan() || x < hom || (x == 0.0 && hom == 0.0 && x.is_sign_negative()) {
            x
        } else {
            hom
        }
    }
    pub fn getGenotypeLikelihoodsCappedByHomRefLikelihood(&self) -> Vec<f64> {
        self.genotypeLikelihoods
            .iter()
            .map(|&x| Self::capByHomRef(x, self.genotypeLikelihoods[0]))
            .collect()
    }
    #[cfg(feature = "jvm-free")]
    pub(crate) fn capGenotypeLikelihoodsByHomRefLikelihood(likelihoods: &mut [f64]) {
        if let Some(&hom) = likelihoods.first() {
            for value in likelihoods {
                *value = Self::capByHomRef(*value, hom);
            }
        }
    }
}

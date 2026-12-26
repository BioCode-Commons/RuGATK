//! Shared Mutect2 filter metadata and evaluation for filters that use
//! the record alone. Filters with learned state can carry that context.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, mutect_error_type::ErrorType};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub trait Mutect2Filter {
    fn accumulateDataForLearning(
        &self,
        _vc: &VariantContext,
        _errors: &crate::error_probabilities::ErrorProbabilities<'_>,
    ) -> HtsResult<()> {
        Ok(())
    }
    fn clearAccumulatedData(&self) {}
    fn learnParametersAndClearAccumulatedData(&self) -> HtsResult<()> {
        self.clearAccumulatedData();
        Ok(())
    }
    fn isVariantFilter(&self) -> bool;
    fn errorType(&self) -> ErrorType;
    fn filterName(&self) -> &'static str;
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str>;
    fn requiredInfoAnnotations(&self) -> &'static [&'static str];
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>>;
}

/// Weighted median used by filters combining several tumor samples.
/// Keep Java integer overflow, stable order for equal keys and Double.compare's
/// ordering of signed zeros and NaNs.
pub fn weightedMedianPosteriorProbability(depthsAndPosteriors: &mut [(i32, f64)]) -> f64 {
    let totalAltDepth = depthsAndPosteriors
        .iter()
        .fold(0i32, |n, p| n.wrapping_add(p.0));
    depthsAndPosteriors.sort_by(|a, b| match (a.1.is_nan(), b.1.is_nan()) {
        (false, false) => a.1.total_cmp(&b.1),
        (x, y) => x.cmp(&y),
    });
    let mut cumulativeAltCount = 0i32;
    for &(n, prob) in depthsAndPosteriors.iter() {
        cumulativeAltCount = cumulativeAltCount.wrapping_add(n);
        if cumulativeAltCount.wrapping_mul(2) >= totalAltDepth {
            return prob;
        }
    }
    0.
}

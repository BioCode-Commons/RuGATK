//! The cache belongs to a traversal. Each value comes from the release Gamma.digamma.
#![allow(non_snake_case)]
use crate::{
    cluster_math::ClusterMath, int_to_double_function_cache::IntToDoubleFunctionCache,
    reference_types::HtsResult,
};
#[derive(Default)]
pub struct DigammaCache {
    values: IntToDoubleFunctionCache,
}
impl DigammaCache {
    pub fn maxSize(&self) -> usize {
        100_000
    }
    pub fn size(&self) -> usize {
        self.values.size()
    }
    pub(crate) fn compute(math: &mut ClusterMath, n: i32) -> HtsResult<f64> {
        math.digamma(n as f64)
    }
    pub(crate) fn get(&mut self, math: &mut ClusterMath, i: i32) -> HtsResult<f64> {
        self.getWith(i, |n| Self::compute(math, n))
    }
    pub(crate) fn getWith(
        &mut self,
        i: i32,
        compute: impl FnMut(i32) -> HtsResult<f64>,
    ) -> HtsResult<f64> {
        let limit = self.maxSize();
        self.values.get(i, limit, compute)
    }
}

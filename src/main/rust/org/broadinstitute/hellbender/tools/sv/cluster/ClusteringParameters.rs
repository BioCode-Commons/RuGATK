//! Pairwise thresholds for canonical SV linkage.
#![allow(non_snake_case)]
#[derive(Clone, Copy)]
pub(crate) struct ClusteringParameters {
    pub(crate) reciprocalOverlap: f64,
    pub(crate) sizeSimilarity: f64,
    pub(crate) window: i32,
    pub(crate) sampleOverlap: f64,
}
impl ClusteringParameters {
    pub(crate) fn new(
        reciprocalOverlap: f64,
        sizeSimilarity: f64,
        window: i32,
        sampleOverlap: f64,
    ) -> Self {
        Self {
            reciprocalOverlap,
            sizeSimilarity,
            window,
            sampleOverlap,
        }
    }
}

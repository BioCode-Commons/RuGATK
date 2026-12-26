//! Per-locus read statistics for the DRAGstr estimator.
#![allow(non_snake_case)]
use crate::dragstr_locus::DragstrLocus;
#[derive(Clone, Copy)]
pub(crate) struct DragstrLocusCase {
    pub(crate) locus: DragstrLocus,
    pub(crate) depth: i32,
    pub(crate) indels: i32,
    pub(crate) minMQ: i32,
    pub(crate) nSup: i32,
}
impl DragstrLocusCase {
    pub(crate) fn create(locus: DragstrLocus) -> Self {
        Self {
            locus,
            depth: 0,
            indels: 0,
            minMQ: 255,
            nSup: 0,
        }
    }
    pub(crate) fn qualifies(&self, minDepth: i32, minMQ: i32, maxSup: i32) -> bool {
        self.depth >= minDepth && self.minMQ >= minMQ && self.nSup <= maxSup
    }
}

//! Remove a chain only when every edge is non-reference and below threshold.
#![allow(non_snake_case)]
use crate::{chain_pruner::ChainPruner, kmer::invalid, path::Path, failure::HtsResult};
pub struct LowWeightChainPruner {
    pruneFactor: i32,
}
impl LowWeightChainPruner {
    pub fn new(pruneFactor: i32) -> HtsResult<Self> {
        if pruneFactor < 0 {
            return Err(invalid(format!(
                "pruneFactor must be >= 0 but got {pruneFactor}"
            )));
        }
        Ok(Self { pruneFactor })
    }
    fn needsPruning(&self, chain: &Path<'_>) -> bool {
        chain.getEdges().iter().all(|&i| {
            let e = &chain.getGraph().edgeSet()[i].weight;
            e.getPruningMultiplicity() < self.pruneFactor && !e.isRef()
        })
    }
}
impl ChainPruner for LowWeightChainPruner {
    fn chainsToRemove<'a, 'g>(
        &self,
        _env: &mut crate::base_vertex::GraphContext,
        chains: &'a [Path<'g>],
    ) -> HtsResult<Vec<&'a Path<'g>>> {
        Ok(chains.iter().filter(|p| self.needsPruning(p)).collect())
    }
}

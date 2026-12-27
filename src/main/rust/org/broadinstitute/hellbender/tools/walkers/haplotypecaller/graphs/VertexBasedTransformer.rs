//! Restart each scan at the head of the insertion-ordered vertex set after a change.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, seq_graph::SeqGraph};
use crate::base_vertex::GraphContext;
pub trait VertexBasedTransformer {
    fn tryToTransform(
        &mut self,
        env: &mut GraphContext,
        graph: &mut SeqGraph,
        v: usize,
    ) -> HtsResult<bool>;
    fn transformUntilComplete(
        &mut self,
        env: &mut GraphContext,
        graph: &mut SeqGraph,
    ) -> HtsResult<bool> {
        let mut changed = false;
        'scan: loop {
            for v in 0..graph.vertexSet().len() {
                if self.tryToTransform(env, graph, v)? {
                    changed = true;
                    continue 'scan;
                }
            }
            return Ok(changed);
        }
    }
}

//! Factor sequence shared by all branches of a two-level diamond.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, seq_graph::SeqGraph,
    shared_vertex_sequence_splitter::SharedVertexSequenceSplitter,
    vertex_based_transformer::VertexBasedTransformer,
};
use crate::base_vertex::GraphContext;
pub struct MergeDiamonds;
impl VertexBasedTransformer for MergeDiamonds {
    fn tryToTransform(
        &mut self,
        env: &mut GraphContext,
        g: &mut SeqGraph,
        top: usize,
    ) -> HtsResult<bool> {
        if g.outgoingEdgesOf(top).len() <= 1 {
            return Ok(false);
        }
        let middles = g.outgoingVerticesOf(top);
        let mut bottom = None;
        for &v in &middles {
            if g.incomingEdgesOf(v).len() != 1 || g.outgoingEdgesOf(v).is_empty() {
                return Ok(false);
            }
            for &e in g.outgoingEdgesOf(v) {
                let target = g.getEdgeTarget(e);
                if *bottom.get_or_insert(target) != target {
                    return Ok(false);
                }
            }
        }
        let bot = bottom.expect("nonempty branches");
        if g.incomingEdgesOf(bot).len() != middles.len() {
            return Ok(false);
        }
        let splitter = SharedVertexSequenceSplitter::new(g, middles)?;
        if !splitter.meetsMinMergableSequenceForEitherPrefixOrSuffix(1) {
            return Ok(false);
        }
        splitter.splitAndUpdate(env, g, top, Some(bot))
    }
}

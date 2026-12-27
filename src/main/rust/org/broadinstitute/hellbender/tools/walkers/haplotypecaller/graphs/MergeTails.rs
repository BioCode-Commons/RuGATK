//! Merge terminal branches with at least ten matching suffix bases.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, seq_graph::SeqGraph,
    shared_vertex_sequence_splitter::SharedVertexSequenceSplitter,
    vertex_based_transformer::VertexBasedTransformer,
};
use crate::base_vertex::GraphContext;
const MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES: usize = 10;
pub struct MergeTails;
impl VertexBasedTransformer for MergeTails {
    fn tryToTransform(
        &mut self,
        env: &mut GraphContext,
        g: &mut SeqGraph,
        top: usize,
    ) -> HtsResult<bool> {
        if g.outgoingEdgesOf(top).len() <= 1 {
            return Ok(false);
        }
        let tails = g.outgoingVerticesOf(top);
        if tails
            .iter()
            .any(|&v| !g.isSink(v) || g.incomingEdgesOf(v).len() > 1)
        {
            return Ok(false);
        }
        let splitter = SharedVertexSequenceSplitter::new(g, tails)?;
        if !splitter
            .meetsMinMergableSequenceForSuffix(MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES)
        {
            return Ok(false);
        }
        splitter.splitAndUpdate(env, g, top, None)
    }
}

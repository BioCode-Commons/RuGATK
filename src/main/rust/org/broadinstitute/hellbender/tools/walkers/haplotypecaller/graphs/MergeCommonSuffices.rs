//! Repeated common suffix merging after splitting.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, seq_graph::SeqGraph, shared_sequence_merger,
    vertex_based_transformer::VertexBasedTransformer,
};
use crate::base_vertex::GraphContext;
pub struct MergeCommonSuffices;
impl VertexBasedTransformer for MergeCommonSuffices {
    fn tryToTransform(&mut self, env: &mut GraphContext, g: &mut SeqGraph, v: usize) -> HtsResult<bool> {
        shared_sequence_merger::merge(env, g, v)
    }
}

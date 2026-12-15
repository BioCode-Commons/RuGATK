//! Repeated common suffix merging after splitting.
#![allow(non_snake_case)]
use crate::{
    reference_types::HtsResult, seq_graph::SeqGraph, shared_sequence_merger,
    vertex_based_transformer::VertexBasedTransformer,
};
use jni::JNIEnv;
pub struct MergeCommonSuffices;
impl VertexBasedTransformer for MergeCommonSuffices {
    fn tryToTransform(&mut self, env: &mut JNIEnv, g: &mut SeqGraph, v: usize) -> HtsResult<bool> {
        shared_sequence_merger::merge(env, g, v)
    }
}

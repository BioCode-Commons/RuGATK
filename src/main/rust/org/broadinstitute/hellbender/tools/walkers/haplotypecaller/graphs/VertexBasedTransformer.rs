//! Restart each scan at the head of the insertion-ordered vertex set after a change.
#![allow(non_snake_case)]
use crate::{reference_types::HtsResult, seq_graph::SeqGraph};
use jni::JNIEnv;
pub trait VertexBasedTransformer {
    fn tryToTransform(
        &mut self,
        env: &mut JNIEnv,
        graph: &mut SeqGraph,
        v: usize,
    ) -> HtsResult<bool>;
    fn transformUntilComplete(
        &mut self,
        env: &mut JNIEnv,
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

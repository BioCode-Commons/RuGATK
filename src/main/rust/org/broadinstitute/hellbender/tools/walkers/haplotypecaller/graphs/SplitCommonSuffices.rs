//! Each bottom is considered only once per transform, including failed splits.
#![allow(non_snake_case)]
use crate::{
    common_suffix_splitter, failure::HtsResult, seq_graph::SeqGraph,
    vertex_based_transformer::VertexBasedTransformer,
};
use crate::base_vertex::GraphContext;
#[derive(Default)]
pub struct SplitCommonSuffices {
    alreadySplit: Vec<bool>,
}
impl VertexBasedTransformer for SplitCommonSuffices {
    fn tryToTransform(
        &mut self,
        env: &mut GraphContext,
        g: &mut SeqGraph,
        bottom: usize,
    ) -> HtsResult<bool> {
        self.alreadySplit.resize(g.vertices.len(), false);
        if std::mem::replace(&mut self.alreadySplit[bottom], true) {
            return Ok(false);
        }
        let Some(ids) = common_suffix_splitter::split(env, g, bottom)? else {
            return Ok(false);
        };
        // Preserve vertex identity across compaction. New vertices are unseen.
        let mut seen = vec![false; g.vertices.len()];
        for (id, visited) in ids.into_iter().zip(&self.alreadySplit) {
            if let Some(v) = id {
                seen[v] = *visited;
            }
        }
        self.alreadySplit = seen;
        Ok(true)
    }
}

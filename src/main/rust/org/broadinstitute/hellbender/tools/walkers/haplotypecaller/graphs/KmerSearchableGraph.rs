//! The returned index is scoped to the current graph topology.
#![allow(non_snake_case)]
use crate::{kmer::Kmer, read_threading_graph::ReadThreadingGraph};
pub trait KmerSearchableGraph {
    fn findKmer(&self, k: &Kmer) -> Option<usize>;
    fn getKmerSize(&self) -> i32;
}
impl KmerSearchableGraph for ReadThreadingGraph {
    fn findKmer(&self, k: &Kmer) -> Option<usize> {
        ReadThreadingGraph::findKmer(self, k)
    }
    fn getKmerSize(&self) -> i32 {
        self.graph.getKmerSize()
    }
}

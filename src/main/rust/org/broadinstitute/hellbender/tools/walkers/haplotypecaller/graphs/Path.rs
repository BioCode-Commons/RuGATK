//! Paths borrow their graph, so vertex and edge IDs stay valid until the path is dropped.
#![allow(non_snake_case)]
use crate::{
    read_threading_graph::ReadThreadingGraph,
    failure::{Failure, HtsResult},
};
pub trait PathGraph {
    type Vertex: crate::base_graph::VertexKey
        + std::ops::Deref<Target = crate::base_vertex::BaseVertex>;
    fn baseGraph(&self) -> &crate::base_graph::BaseGraph<Self::Vertex>;
    fn additional(&self, v: usize, source: bool) -> HtsResult<&[u8]>;
}
impl PathGraph for ReadThreadingGraph {
    type Vertex = crate::multi_de_bruijn_vertex::MultiDeBruijnVertex;
    fn baseGraph(&self) -> &crate::base_graph::BaseGraph<Self::Vertex> {
        self
    }
    fn additional(&self, v: usize, source: bool) -> HtsResult<&[u8]> {
        self.vertexSet()[v].getAdditionalSequence(source)
    }
}
impl PathGraph for crate::base_graph::BaseGraph<crate::seq_vertex::SeqVertex> {
    type Vertex = crate::seq_vertex::SeqVertex;
    fn baseGraph(&self) -> &Self {
        self
    }
    fn additional(&self, v: usize, source: bool) -> HtsResult<&[u8]> {
        Ok(self.vertexSet()[v].getAdditionalSequence(source))
    }
}
pub struct Path<'g, G = ReadThreadingGraph> {
    graph: &'g G,
    edgesInOrder: Vec<usize>,
    lastVertex: usize,
}
impl<'g, G: PathGraph> Path<'g, G> {
    pub fn new(initialVertex: usize, graph: &'g G) -> Self {
        Self {
            graph,
            lastVertex: initialVertex,
            edgesInOrder: vec![],
        }
    }
    pub(crate) fn fromEdges(edgesInOrder: Vec<usize>, lastVertex: usize, graph: &'g G) -> Self {
        Self {
            graph,
            edgesInOrder,
            lastVertex,
        }
    }
    pub fn append(&self, edge: usize) -> HtsResult<Self> {
        if self.graph.baseGraph().getEdgeSource(edge) != self.lastVertex {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Edges added to path must be contiguous.".into(),
            ));
        }
        let mut edges = Vec::with_capacity(self.edgesInOrder.len() + 1);
        edges.extend_from_slice(&self.edgesInOrder);
        edges.push(edge);
        Ok(Self::fromEdges(
            edges,
            self.graph.baseGraph().getEdgeTarget(edge),
            self.graph,
        ))
    }
    pub fn getGraph(&self) -> &'g G {
        self.graph
    }
    pub fn getEdges(&self) -> &[usize] {
        &self.edgesInOrder
    }
    pub fn getLastEdge(&self) -> HtsResult<usize> {
        self.edgesInOrder.last().copied().ok_or_else(|| {
            Failure(
                3,
                "java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 0".into(),
            )
        })
    }
    pub fn length(&self) -> i32 {
        self.edgesInOrder.len() as i32
    }
    pub fn getLastVertex(&self) -> usize {
        self.lastVertex
    }
    pub fn getFirstVertex(&self) -> usize {
        self.edgesInOrder.first().map_or(self.lastVertex, |&e| {
            self.graph.baseGraph().getEdgeSource(e)
        })
    }
    pub fn getVertices(&self) -> impl Iterator<Item = usize> + '_ {
        std::iter::once(self.getFirstVertex()).chain(
            self.edgesInOrder
                .iter()
                .map(|&e| self.graph.baseGraph().getEdgeTarget(e)),
        )
    }
    pub fn containsVertex(&self, v: usize) -> bool {
        self.getVertices().any(|k| k == v)
    }
    pub fn getBases(&self) -> HtsResult<Vec<u8>> {
        let mut out = Vec::with_capacity(
            self.graph.baseGraph().getKmerSize() as usize + self.edgesInOrder.len(),
        );
        for (i, v) in self.getVertices().enumerate() {
            out.extend_from_slice(self.graph.additional(v, i == 0)?);
        }
        Ok(out)
    }
}
impl<G: PathGraph> std::fmt::Display for Path<'_, G> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("Path{path=")?;
        for (i, v) in self.getVertices().enumerate() {
            if i != 0 {
                f.write_str("->")?;
            }
            f.write_str(&self.graph.baseGraph().vertexSet()[v].getSequenceString())?;
        }
        f.write_str("}")
    }
}

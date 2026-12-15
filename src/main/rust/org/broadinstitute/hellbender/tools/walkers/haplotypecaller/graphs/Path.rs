//! Paths borrow their graph, so vertex and edge IDs stay valid until the path is dropped.
#![allow(non_snake_case)]
use crate::{
    read_threading_graph::ReadThreadingGraph,
    reference_types::{Failure, HtsResult},
};
pub struct Path<'g> {
    graph: &'g ReadThreadingGraph,
    edgesInOrder: Vec<usize>,
    lastVertex: usize,
}
impl<'g> Path<'g> {
    pub fn new(initialVertex: usize, graph: &'g ReadThreadingGraph) -> Self {
        Self {
            graph,
            lastVertex: initialVertex,
            edgesInOrder: vec![],
        }
    }
    pub(crate) fn fromEdges(
        edgesInOrder: Vec<usize>,
        lastVertex: usize,
        graph: &'g ReadThreadingGraph,
    ) -> Self {
        Self {
            graph,
            edgesInOrder,
            lastVertex,
        }
    }
    pub fn append(&self, edge: usize) -> HtsResult<Self> {
        if self.graph.getEdgeSource(edge) != self.lastVertex {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Edges added to path must be contiguous.".into(),
            ));
        }
        let mut edges = self.edgesInOrder.clone();
        edges.push(edge);
        Ok(Self::fromEdges(
            edges,
            self.graph.getEdgeTarget(edge),
            self.graph,
        ))
    }
    pub fn getGraph(&self) -> &'g ReadThreadingGraph {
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
        self.edgesInOrder
            .first()
            .map_or(self.lastVertex, |&e| self.graph.getEdgeSource(e))
    }
    pub fn getVertices(&self) -> impl Iterator<Item = usize> + '_ {
        std::iter::once(self.getFirstVertex()).chain(
            self.edgesInOrder
                .iter()
                .map(|&e| self.graph.getEdgeTarget(e)),
        )
    }
    pub fn containsVertex(&self, v: usize) -> bool {
        self.getVertices().any(|k| k == v)
    }
    pub fn getBases(&self) -> HtsResult<Vec<u8>> {
        let mut out =
            Vec::with_capacity(self.graph.getKmerSize() as usize + self.edgesInOrder.len());
        for (i, v) in self.getVertices().enumerate() {
            out.extend_from_slice(self.graph.vertexSet()[v].getAdditionalSequence(i == 0)?);
        }
        Ok(out)
    }
}
impl std::fmt::Display for Path<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("Path{path=")?;
        for (i, v) in self.getVertices().enumerate() {
            if i != 0 {
                f.write_str("->")?;
            }
            f.write_str(&self.graph.vertexSet()[v].getSequenceString())?;
        }
        f.write_str("}")
    }
}

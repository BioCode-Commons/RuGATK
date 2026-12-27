//! Validate ordered endpoints and prepare an acyclic graph for path finding.
#![allow(non_snake_case)]
use crate::base_vertex::GraphContext;
use crate::{
    failure::{Failure, HtsResult},
    kmer::invalid,
    seq_graph::SeqGraph,
};
pub struct KBestHaplotypeFinder<'g> {
    original: &'g SeqGraph,
    filtered: Option<Box<SeqGraph>>,
    sources: Vec<usize>,
    sinks: Vec<bool>,
    ids: Option<Vec<Option<usize>>>,
}
impl<'g> KBestHaplotypeFinder<'g> {
    pub(crate) fn new(
        env: &mut GraphContext,
        graph: &'g SeqGraph,
        sources: Vec<usize>,
        sinks: Vec<usize>,
    ) -> HtsResult<Self> {
        let n = graph.vertexSet().len();
        if sources.iter().any(|&v| v >= n) {
            return Err(invalid("source does not belong to the graph"));
        }
        if sinks.iter().any(|&v| v >= n) {
            return Err(invalid("sink does not belong to the graph"));
        }
        let mut isSink = vec![false; n];
        for &v in &sinks {
            isSink[v] = true;
        }
        let mut finder = Self {
            original: graph,
            filtered: None,
            sources,
            sinks: isSink,
            ids: None,
        };
        if graph.hasCycles(env)? {
            finder.removeCyclesAndVerticesThatDontLeadToSinks(env, &sinks)?;
        }
        Ok(finder)
    }
    fn removeCyclesAndVerticesThatDontLeadToSinks(
        &mut self,
        env: &mut GraphContext,
        sinks: &[usize],
    ) -> HtsResult<()> {
        let g = self.original;
        let mut edges = vec![false; g.edgeSet().len()];
        let mut vertices = vec![false; g.vertexSet().len()];
        let mut found = false;
        for &source in &self.sources {
            let mut visited = vec![false; vertices.len()];
            found |= self.findGuiltyVerticesAndEdgesToRemoveCycles(
                source,
                &mut edges,
                &mut vertices,
                &mut visited,
            );
        }
        if !found {
            let names = |ids: &[usize]| {
                ids.iter()
                    .map(|&i| g.vertexSet()[i].to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            };
            return Err(Failure(3,format!("java.lang.IllegalStateException: could not find any path from the source vertex to the sink vertex after removing cycles: [{}] => [{}]",names(&self.sources),names(sinks))));
        }
        if !edges.iter().chain(&vertices).any(|&x| x) {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: cannot find a way to remove the cycles".into(),
            ));
        }
        let (graph, ids) = g.cloneForSearch(env, &edges, &vertices)?;
        self.sinks = vec![false; graph.vertexSet().len()];
        for &v in sinks {
            if let Some(id) = ids[v] {
                self.sinks[id] = true;
            }
        }
        self.ids = Some(ids);
        self.filtered = Some(Box::new(graph));
        Ok(())
    }
    fn findGuiltyVerticesAndEdgesToRemoveCycles(
        &self,
        v: usize,
        edges: &mut [bool],
        vertices: &mut [bool],
        parents: &mut [bool],
    ) -> bool {
        if self.sinks[v] {
            return true;
        }
        // Upstream keeps all visited non-sinks for this source, even after
        // returning from a branch. This is not a recursion-stack marker.
        parents[v] = true;
        let mut found = false;
        for &e in self.original.outgoingEdgesOf(v) {
            let child = self.original.getEdgeTarget(e);
            if parents[child] {
                edges[e] = true;
            } else {
                found |=
                    self.findGuiltyVerticesAndEdgesToRemoveCycles(child, edges, vertices, parents);
            }
        }
        if !found {
            vertices[v] = true;
        }
        found
    }
    pub fn getGraph(&self) -> &SeqGraph {
        self.filtered.as_deref().unwrap_or(self.original)
    }
    pub(crate) fn sources(&self) -> impl Iterator<Item = HtsResult<usize>> + '_ {
        self.sources.iter().map(|&v| match &self.ids {
            None => Ok(v),
            Some(ids) => ids[v].ok_or_else(|| {
                invalid(format!(
                    "Vertex {} must be part of graph BaseGraph{{kmerSize={}}}",
                    self.original.vertexSet()[v],
                    self.original.getKmerSize()
                ))
            }),
        })
    }
    pub(crate) fn isSink(&self, v: usize) -> bool {
        self.sinks[v]
    }
}

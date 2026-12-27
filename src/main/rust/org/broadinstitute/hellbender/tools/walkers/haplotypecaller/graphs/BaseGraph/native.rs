//! DefaultDirectedGraph accepts self-loops but only one edge per
//! ordered pair. The adjacency lists preserve insertion order.
use super::{BaseGraph, Edge, GraphContext, GraphObjects, Id, IncidentEdges, VertexKey};
use crate::{
    failure::{Failure, HtsResult},
    kmer::invalid,
    multi_sample_edge::MultiSampleEdge,
};

impl<V: VertexKey> BaseGraph<V> {
    pub fn new(context: &mut GraphContext, kmerSize: i32) -> HtsResult<Self> {
        if kmerSize <= 0 {
            return Err(invalid(format!("kmerSize must be > 0 but got {kmerSize}")));
        }
        Ok(Self {
            kmerSize,
            keys: Default::default(),
            objects: GraphObjects::new(context)?,
            vertices: vec![],
            edges: vec![],
            incoming: vec![],
            outgoing: vec![],
        })
    }

    pub fn hasCycles(&self, _: &mut GraphContext) -> HtsResult<bool> {
        let mut incoming: Vec<_> = self.incoming.iter().map(|edges| edges.len()).collect();
        let mut ready: Vec<_> = self.getSources().collect();
        let mut remaining = self.vertices.len();
        while let Some(source) = ready.pop() {
            remaining -= 1;
            for &id in self.outgoing[source].iter() {
                let target = self.edges[id].target;
                incoming[target] -= 1;
                if incoming[target] == 0 {
                    ready.push(target);
                }
            }
        }
        Ok(remaining != 0)
    }

    pub(crate) fn addVertex(&mut self, _: &mut GraphContext, vertex: V) -> HtsResult<Id> {
        if !self.keys.insert(vertex.graphKey()) {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Duplicate vertex identity".into(),
            ));
        }
        let id = self.vertices.len();
        self.vertices.push(vertex);
        self.incoming.push(IncidentEdges::Empty);
        self.outgoing.push(IncidentEdges::Empty);
        Ok(id)
    }

    pub(crate) fn addEdge(
        &mut self,
        _: &mut GraphContext,
        source: Id,
        target: Id,
        weight: MultiSampleEdge,
    ) -> HtsResult<bool> {
        if source >= self.vertices.len() || target >= self.vertices.len() {
            return Err(invalid("no such vertex in graph"));
        }
        if self.outgoing[source]
            .iter()
            .any(|&i| self.edges[i].target == target)
        {
            return Ok(false);
        }
        let id = self.edges.len();
        self.edges.push(Edge {
            source,
            target,
            weight,
        });
        self.incoming[target].push(id);
        self.outgoing[source].push(id);
        Ok(true)
    }

    pub(crate) fn removeEdge(&mut self, _: &mut GraphContext, index: Id) -> HtsResult<Edge> {
        for group in self.incoming.iter_mut().chain(&mut self.outgoing) {
            group.remove_and_reindex(index);
        }
        Ok(self.edges.remove(index))
    }
}

impl BaseGraph<crate::seq_vertex::SeqVertex> {
    /// Shallow graph copy: preserve the original sequence/identity keys,
    /// compact its independent incidence lists, and retain the input graph.
    pub(crate) fn cloneForSearch(
        &self,
        env: &mut GraphContext,
        discard: &[bool],
        remove: &[bool],
    ) -> HtsResult<(Self, Vec<Option<usize>>)> {
        let mut result = Self {
            kmerSize: self.kmerSize,
            keys: self.keys.clone(),
            objects: GraphObjects::new(env)?,
            vertices: self.vertices.iter().map(|v| v.sharedKey()).collect(),
            edges: self.edges.clone(),
            incoming: self.incoming.clone(),
            outgoing: self.outgoing.clone(),
        };
        let keep: Vec<_> = remove.iter().map(|b| !*b).collect();
        let removed: Vec<_> = self
            .edges
            .iter()
            .zip(discard)
            .map(|(edge, &reject)| reject || remove[edge.source] || remove[edge.target])
            .collect();
        let ids = result.retainSubgraph(env, &keep, &removed)?;
        Ok((result, ids))
    }
}

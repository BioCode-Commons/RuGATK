//! Maximal linear chains in GATK source and outgoing-edge order.
#![allow(non_snake_case)]
use crate::{path::Path, read_threading_graph::ReadThreadingGraph, failure::HtsResult};
use crate::base_vertex::GraphContext;
use std::collections::VecDeque;
pub trait ChainPruner {
    fn chainsToRemove<'a, 'g>(
        &self,
        env: &mut GraphContext,
        chains: &'a [Path<'g>],
    ) -> HtsResult<Vec<&'a Path<'g>>>;
    fn pruneLowWeightChains(
        &self,
        env: &mut GraphContext,
        graph: &mut ReadThreadingGraph,
    ) -> HtsResult<()> {
        let mut remove = vec![false; graph.edgeSet().len()];
        for chain in self.chainsToRemove(env, &findAllChains(graph))? {
            for &e in chain.getEdges() {
                remove[e] = true;
            }
        }
        graph.removeChainsAndOrphans(env, &remove)
    }
}
pub fn findAllChains(graph: &ReadThreadingGraph) -> Vec<Path<'_>> {
    let mut chainStarts: VecDeque<_> = graph.getSources().collect();
    let mut chains = vec![];
    let mut alreadySeen = vec![false; graph.vertexSet().len()];
    for &i in &chainStarts {
        alreadySeen[i] = true;
    }
    while let Some(start) = chainStarts.pop_front() {
        for &edge in graph.outgoingEdgesOf(start) {
            let chain = findChain(edge, graph);
            let end = chain.getLastVertex();
            chains.push(chain);
            if !alreadySeen[end] {
                chainStarts.push_back(end);
                alreadySeen[end] = true;
            }
        }
    }
    chains
}
fn findChain(edge: usize, graph: &ReadThreadingGraph) -> Path<'_> {
    let mut edges = vec![edge];
    let first = graph.getEdgeSource(edge);
    let mut last = graph.getEdgeTarget(edge);
    while let &[next] = graph.outgoingEdgesOf(last) {
        if graph.incomingEdgesOf(last).len() > 1 || last == first {
            break;
        }
        edges.push(next);
        last = graph.getEdgeTarget(next);
    }
    Path::fromEdges(edges, last, graph)
}

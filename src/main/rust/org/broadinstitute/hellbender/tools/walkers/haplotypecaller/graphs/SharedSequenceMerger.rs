//! Combine identical predecessors and a common successor.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, seq_graph::SeqGraph, seq_vertex::SeqVertex};
use crate::base_vertex::GraphContext;
fn canMerge(g: &SeqGraph, v: usize, prevs: &[usize]) -> bool {
    let Some(&first) = prevs.first() else {
        return false;
    };
    prevs.iter().all(|&prev| {
        g.vertices[prev].seqEquals(&g.vertices[first])
            && matches!(g.outgoingEdgesOf(prev),[e] if g.getEdgeTarget(*e)==v)
            && !g.isSource(prev)
    })
}
pub(crate) fn merge(env: &mut GraphContext, g: &mut SeqGraph, v: usize) -> HtsResult<bool> {
    let mut prevs = g.incomingVerticesOf(v);
    if !canMerge(g, v, &prevs) {
        return Ok(false);
    }
    let bases = [
        g.vertices[prevs[0]].getSequence(),
        g.vertices[v].getSequence(),
    ]
    .concat();
    let newV = SeqVertex::newIn(env, &g.objects, bases.into())?;
    let added = g.addVertex(env, newV)?;
    for &prev in &prevs {
        for i in 0..g.incomingEdgesOf(prev).len() {
            let e = g.incomingEdgesOf(prev)[i];
            g.addEdge(env, g.getEdgeSource(e), added, g.edges[e].weight.copy()?)?;
        }
    }
    for i in 0..g.outgoingEdgesOf(v).len() {
        let e = g.outgoingEdgesOf(v)[i];
        g.addEdge(env, added, g.getEdgeTarget(e), g.edges[e].weight.copy()?)?;
    }
    prevs.push(v);
    g.removeAllVertices(env, &prevs)?;
    Ok(true)
}

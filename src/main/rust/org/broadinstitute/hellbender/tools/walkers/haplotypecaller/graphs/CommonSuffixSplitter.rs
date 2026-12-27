//! Split safe incoming branches into a prefix and a distinct suffix vertex.
#![allow(non_snake_case)]
use crate::{
    base_edge::BaseEdge,
    graph_utils::{commonMaximumSuffixLength, minKmerLength},
    multi_sample_edge::MultiSampleEdge,
    failure::HtsResult,
    seq_graph::SeqGraph,
    seq_vertex::SeqVertex,
};
use crate::base_vertex::GraphContext;
use std::rc::Rc;

fn safeToSplit(g: &SeqGraph, bottom: usize, mids: &[usize]) -> bool {
    mids.iter().all(|&mid| {
        mid != bottom
            && matches!(g.outgoingEdgesOf(mid),[e] if g.getEdgeTarget(*e)==bottom)
            && !g
                .outgoingEdgesOf(bottom)
                .iter()
                .any(|&e| g.getEdgeTarget(e) == mid)
    })
}
fn commonSuffix(g: &SeqGraph, bottom: usize, mids: &[usize]) -> HtsResult<Option<Rc<[u8]>>> {
    if mids.len() < 2 || !safeToSplit(g, bottom, mids) {
        return Ok(None);
    }
    let kmers: Vec<_> = mids.iter().map(|&v| g.vertices[v].getSequence()).collect();
    let len = commonMaximumSuffixLength(&kmers, minKmerLength(&kmers))?;
    if len == 0
        || mids
            .iter()
            .find(|&&v| g.isRefSource(v))
            .is_some_and(|&v| g.vertices[v].length() == len)
        || mids.iter().all(|&v| g.vertices[v].length() == len)
    {
        return Ok(None);
    }
    let first = kmers[0];
    Ok(Some(first[first.len() - len as usize..].into()))
}
pub(crate) fn split(
    env: &mut GraphContext,
    g: &mut SeqGraph,
    bottom: usize,
) -> HtsResult<Option<Vec<Option<usize>>>> {
    if g.incomingEdgesOf(bottom).len() < 2 {
        return Ok(None);
    }
    let mids = g.incomingVerticesOf(bottom);
    let Some(suffix) = commonSuffix(g, bottom, &mids)? else {
        return Ok(None);
    };
    for &mid in &mids {
        let v = SeqVertex::newIn(env, &g.objects, suffix.clone())?;
        let s = g.addVertex(env, v)?;
        let out = g.outgoingEdgesOf(mid)[0];
        let target = if let Some(prefix) = g.vertices[mid].withoutSuffix(env, &suffix)? {
            let p = g.addVertex(env, prefix)?;
            let edge = BaseEdge::new(g.edges[out].weight.isRef(), 1)?;
            g.addEdge(env, p, s, MultiSampleEdge::fromBaseEdge(edge))?;
            p
        } else {
            s
        };
        g.addEdge(env, s, g.getEdgeTarget(out), g.edges[out].weight.copy()?)?;
        for i in 0..g.incomingEdgesOf(mid).len() {
            let e = g.incomingEdgesOf(mid)[i];
            g.addEdge(env, g.getEdgeSource(e), target, g.edges[e].weight.copy()?)?;
        }
    }
    Ok(Some(g.removeAllVertices(env, &mids)?))
}

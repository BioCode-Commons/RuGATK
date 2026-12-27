//! Factor a common prefix and suffix via a temporary JGraphT sequence graph.
#![allow(non_snake_case)]
use crate::{
    base_edge::BaseEdge,
    graph_utils::{commonMaximumPrefixLength, commonMaximumSuffixLength, minKmerLength},
    multi_sample_edge::MultiSampleEdge,
    failure::HtsResult,
    seq_graph::SeqGraph,
    seq_vertex::SeqVertex,
};
use crate::base_vertex::GraphContext;
pub(crate) struct SharedVertexSequenceSplitter {
    toSplits: Vec<usize>,
    prefix: Vec<u8>,
    suffix: Vec<u8>,
}
impl SharedVertexSequenceSplitter {
    // Callers have checked the branch count and connectivity. Delay JVM
    // identity allocation until insertion, when Java first hashes the keys.
    pub(crate) fn new(g: &SeqGraph, toSplits: Vec<usize>) -> HtsResult<Self> {
        let kmers: Vec<_> = toSplits
            .iter()
            .map(|&v| g.vertices[v].getSequence())
            .collect();
        let prefixLen = commonMaximumPrefixLength(&kmers);
        let suffixLen = commonMaximumSuffixLength(&kmers, minKmerLength(&kmers) - prefixLen)?;
        let k = kmers[0];
        Ok(Self {
            toSplits,
            prefix: k[..prefixLen as usize].into(),
            suffix: k[k.len() - suffixLen as usize..].into(),
        })
    }
    pub(crate) fn meetsMinMergableSequenceForEitherPrefixOrSuffix(&self, min: usize) -> bool {
        self.prefix.len() >= min || self.meetsMinMergableSequenceForSuffix(min)
    }
    pub(crate) fn meetsMinMergableSequenceForSuffix(&self, min: usize) -> bool {
        self.suffix.len() >= min
    }
    pub(crate) fn splitAndUpdate(
        self,
        env: &mut GraphContext,
        g: &mut SeqGraph,
        top: usize,
        bottom: Option<usize>,
    ) -> HtsResult<bool> {
        let split = self.split(env, g)?;
        self.updateGraph(env, g, split, top, bottom)?;
        Ok(true)
    }
    fn processEdgeToRemove(g: &SeqGraph, v: usize, edges: &[usize]) -> HtsResult<MultiSampleEdge> {
        match edges.first() {
            Some(&edge) => g.edges[edge].weight.copy(),
            None => Ok(MultiSampleEdge::fromBaseEdge(BaseEdge::new(
                g.isReferenceNode(v),
                0,
            )?)),
        }
    }
    fn split(&self, env: &mut GraphContext, outer: &SeqGraph) -> HtsResult<SeqGraph> {
        let mut graph = SeqGraph::new(env, outer.getKmerSize())?;
        for seq in [&self.prefix, &self.suffix] {
            let vertex = SeqVertex::newIn(env, &graph.objects, seq.as_slice().into())?;
            graph.addVertex(env, vertex)?;
        }
        for &v in &self.toSplits {
            let to = Self::processEdgeToRemove(outer, v, outer.incomingEdgesOf(v))?;
            let from = Self::processEdgeToRemove(outer, v, outer.outgoingEdgesOf(v))?;
            if let Some(middle) =
                outer.vertices[v].withoutPrefixAndSuffix(env, &self.prefix, &self.suffix)?
            {
                let mid = graph.addVertex(env, middle)?;
                graph.addEdge(env, 0, mid, to)?;
                graph.addEdge(env, mid, 1, from)?;
            } else {
                let mut direct = to.copy()?;
                direct.add(&from);
                graph.addOrUpdateEdge(env, 0, 1, direct)?;
            }
        }
        Ok(graph)
    }
    fn updateGraph(
        &self,
        env: &mut GraphContext,
        outer: &mut SeqGraph,
        mut split: SeqGraph,
        top: usize,
        bottom: Option<usize>,
    ) -> HtsResult<()> {
        let ids = outer.removeAllVertices(env, &self.toSplits)?;
        let top = ids[top].expect("top survives split");
        let bottom = bottom.map(|v| ids[v].expect("bottom survives split"));
        // Move the original JVM keys into the outer graph, including the
        // original split-edge tokens. Edge copies would reset sample support.
        #[cfg(feature = "htsjdk-jni")]
        let keys = (0..split.edges.len())
            .map(|e| split.edgeKey(env, e))
            .collect::<HtsResult<Vec<_>>>()?;
        let mut vertices = std::mem::take(&mut split.vertices).into_iter();
        let prefix = vertices.next().expect("prefix");
        let suffix = vertices.next().expect("suffix");
        let mut mapped = vec![None, None];
        for v in vertices {
            mapped.push(Some(outer.addVertex(env, v)?));
        }
        let directOnly = matches!(split.outgoingEdgesOf(0),[e] if split.getEdgeTarget(*e)==1);
        mapped[0] = Some(if prefix.isEmpty() {
            top
        } else {
            let v = outer.addVertex(env, prefix)?;
            let edge = BaseEdge::makeOREdge(
                split
                    .outgoingEdgesOf(0)
                    .iter()
                    .map(|&e| &*split.edges[e].weight),
                1,
            )?;
            outer.addEdge(env, top, v, MultiSampleEdge::fromBaseEdge(edge))?;
            v
        });
        mapped[1] = if !suffix.isEmpty() || (bottom.is_none() && !directOnly) {
            let v = outer.addVertex(env, suffix)?;
            if let Some(bot) = bottom {
                let edge = BaseEdge::makeOREdge(
                    split
                        .incomingEdgesOf(1)
                        .iter()
                        .map(|&e| &*split.edges[e].weight),
                    1,
                )?;
                outer.addEdge(env, v, bot, MultiSampleEdge::fromBaseEdge(edge))?;
            }
            Some(v)
        } else {
            bottom
        };
        let mut edges = std::mem::take(&mut split.edges)
            .into_iter()
            .map(Some)
            .collect::<Vec<_>>();
        for &id in split
            .outgoingEdgesOf(0)
            .iter()
            .chain(split.incomingEdgesOf(1))
        {
            // A direct prefix->suffix edge occurs in both sets. JGraphT
            // rejects a second insertion of the same edge object.
            if let Some(e) = edges[id].take() {
                if let (Some(u), Some(v)) = (mapped[e.source], mapped[e.target]) {
                    #[cfg(not(feature = "htsjdk-jni"))]
                    outer.addEdge(env, u, v, e.weight)?;
                    #[cfg(feature = "htsjdk-jni")]
                    outer.addEdgeWithKey(env, u, v, e.weight, keys[id].as_obj())?;
                }
            }
        }
        Ok(())
    }
}

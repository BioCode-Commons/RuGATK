//! Evidence trees for linked de Bruijn traversal. Edge identifiers are stable
//! after construction, so the second pass can record just branching decisions.
#![allow(non_snake_case)]
use crate::{
    abstract_read_threading_graph::SequenceForKmers,
    base_vertex::GraphContext,
    failure::{Failure, HtsResult},
    kmer::Kmer,
    multi_de_bruijn_vertex::MultiDeBruijnVertex,
    multi_sample_edge::MultiSampleEdge,
    read_threading_graph::ReadThreadingGraph,
};
use std::{
    collections::{BTreeMap, HashSet},
    ops::Deref,
    rc::Rc,
};

#[derive(Default)]
pub struct ThreadingNode {
    children: Vec<(usize, usize)>,
    count: i32,
    stop: bool,
}
impl ThreadingNode {
    pub fn getChildrenNodes(&self) -> &[(usize, usize)] {
        &self.children
    }
    pub fn getEvidenceCount(&self) -> i32 {
        self.count
    }
    pub fn isSymbolicEnd(&self) -> bool {
        self.stop
    }
    pub fn hasNoEvidence(&self) -> bool {
        self.children.is_empty()
    }
    pub fn child(&self, edge: usize) -> Option<usize> {
        self.children.iter().find(|t| t.0 == edge).map(|t| t.1)
    }
}
#[derive(Copy, Clone)]
pub struct ThreadingTree {
    pub vertex: usize,
    root: usize,
}
impl ThreadingTree {
    pub fn getRootNode(&self) -> usize {
        self.root
    }
}

#[derive(Default)]
struct Forest {
    trees: BTreeMap<usize, ThreadingTree>,
    nodes: Vec<ThreadingNode>,
}
impl Forest {
    fn add(&mut self, v: usize, active: &mut Vec<usize>) {
        let tree = self.trees.entry(v).or_insert_with(|| {
            let root = self.nodes.len();
            self.nodes.push(ThreadingNode::default());
            ThreadingTree { vertex: v, root }
        });
        let n = &mut self.nodes[tree.root];
        n.count = n.count.wrapping_add(1);
        active.push(tree.root);
    }
    fn advance(&mut self, active: &mut [usize], e: usize, stop: bool) {
        for id in active {
            let child = match self.nodes[*id].child(e) {
                Some(i) => i,
                None => {
                    let i = self.nodes.len();
                    self.nodes.push(ThreadingNode {
                        stop,
                        ..Default::default()
                    });
                    self.nodes[*id].children.push((e, i));
                    i
                }
            };
            self.nodes[child].count = self.nodes[child].count.wrapping_add(1);
            *id = child;
        }
    }
}

pub struct JunctionTreeLinkedDeBruijnGraph {
    graph: ReadThreadingGraph,
    forest: Forest,
    stop: Option<usize>,
}
impl Deref for JunctionTreeLinkedDeBruijnGraph {
    type Target = ReadThreadingGraph;
    fn deref(&self) -> &Self::Target {
        &self.graph
    }
}
impl ReadThreadingGraph {
    pub(crate) fn linkedReferencePath(
        &self,
        start: usize,
        up: bool,
        blacklist: Option<usize>,
    ) -> Vec<usize> {
        let reference = self.referencePath().unwrap_or_default();
        if up {
            return match reference.iter().position(|&v| v == start) {
                None => vec![start],
                Some(i) => reference[..=i].iter().rev().copied().collect(),
            };
        }
        let mut out = Vec::new();
        let mut seen = HashSet::new();
        let mut cur = start;
        while seen.insert(cur) {
            if let Some(i) = reference.iter().rposition(|&v| v == cur) {
                out.extend_from_slice(&reference[i..]);
                break;
            }
            out.push(cur);
            let mut candidates = self
                .outgoingEdgesOf(cur)
                .iter()
                .copied()
                .filter(|&e| Some(e) != blacklist);
            let Some(e) = candidates.next() else { break };
            if candidates.next().is_some() {
                break;
            }
            cur = self.getEdgeTarget(e);
        }
        out
    }
}

fn err(s: &str) -> Failure {
    Failure(3, s.into())
}
impl JunctionTreeLinkedDeBruijnGraph {
    pub(crate) fn fromThreadedGraph(graph: ReadThreadingGraph) -> HtsResult<Self> {
        if !graph.linked || !graph.alreadyBuilt {
            return Err(err("Expected a built linked graph"));
        }
        Ok(Self {
            graph,
            forest: Forest::default(),
            stop: None,
        })
    }
    pub fn new(ctx: &mut GraphContext, k: i32) -> HtsResult<Self> {
        Self::withOptions(ctx, k, 6, 1)
    }
    pub fn withOptions(
        ctx: &mut GraphContext,
        k: i32,
        min_quality: i8,
        pruning_samples: i32,
    ) -> HtsResult<Self> {
        let mut graph = ReadThreadingGraph::withOptions(ctx, k, min_quality, pruning_samples)?;
        graph.linked = true;
        Ok(Self {
            graph,
            forest: Forest::default(),
            stop: None,
        })
    }
    /// Topology must be pruned before collecting junction evidence. After that
    /// point, moving edges would invalidate both the trees and path indices.
    pub fn builder(&mut self) -> HtsResult<&mut ReadThreadingGraph> {
        if self.stop.is_some() {
            return Err(err("Graph already has junction trees"));
        }
        Ok(&mut self.graph)
    }
    pub fn getReferenceSourceVertex(&self) -> Option<usize> {
        self.referencePath()?.first().copied()
    }
    pub fn getReferenceSinkVertex(&self) -> Option<usize> {
        self.referencePath()?.last().copied()
    }
    pub fn getReferenceBytes(
        &self,
        from: usize,
        to: usize,
        start: bool,
        stop: bool,
    ) -> HtsResult<Vec<u8>> {
        let p = self
            .referencePath()
            .ok_or_else(|| err("Missing reference path"))?;
        let a = p.iter().position(|&v| v == from).map_or(0, |i| i + 1);
        let b = p.iter().rposition(|&v| v == to).unwrap_or(0);
        let mut bases = vec![];
        let mut append = |v: usize, full: bool| -> HtsResult<()> {
            let vertex = self
                .vertexSet()
                .get(v)
                .ok_or_else(|| err("Missing reference vertex"))?;
            bases.extend_from_slice(vertex.getAdditionalSequence(full || self.isSource(v))?);
            Ok(())
        };
        if start {
            append(from, true)?;
        }
        if a < b {
            for &v in &p[a..b] {
                append(v, false)?;
            }
        }
        if stop {
            append(to, false)?;
        }
        Ok(bases)
    }
    pub fn node(&self, id: usize) -> &ThreadingNode {
        &self.forest.nodes[id]
    }
    pub fn getJunctionTreeForNode(&self, v: usize) -> Option<&ThreadingTree> {
        self.forest.trees.get(&v)
    }
    pub fn getReadThreadingJunctionTrees(
        &self,
        pruned: bool,
    ) -> impl Iterator<Item = &ThreadingTree> {
        self.forest
            .trees
            .values()
            .filter(move |t| !pruned || !self.node(t.root).hasNoEvidence())
    }
    pub fn pruneJunctionTrees(&mut self, min: i32) {
        let nodes = &mut self.forest.nodes;
        for i in 0..nodes.len() {
            let mut children = std::mem::take(&mut nodes[i].children);
            children.retain(|&(_, id)| nodes[id].count >= min);
            nodes[i].children = children;
        }
        self.forest
            .trees
            .retain(|_, t| !nodes[t.root].hasNoEvidence());
    }
    pub fn postProcessForHaplotypeFinding(&mut self, ctx: &mut GraphContext) -> HtsResult<()> {
        if self.stop.is_some() {
            return Err(err("Graph already has junction trees"));
        }
        let p = self
            .referencePath()
            .ok_or_else(|| err("Missing reference path"))?;
        let ids = p
            .windows(2)
            .map(|pair| {
                self.outgoingEdgesOf(pair[0])
                    .iter()
                    .copied()
                    .find(|&e| self.getEdgeTarget(e) == pair[1])
                    .ok_or_else(|| err("Missing reference edge"))
            })
            .collect::<HtsResult<Vec<_>>>()?;
        for (i, e) in ids.into_iter().enumerate() {
            self.graph.graph.edges[e].weight.addReferenceIndex(i as i32);
        }
        self.generateJunctionTrees(ctx)?;
        self.pruneJunctionTrees(1);
        Ok(())
    }
    pub fn generateJunctionTrees(&mut self, ctx: &mut GraphContext) -> HtsResult<()> {
        if !self.alreadyBuilt {
            return Err(err("Assembly graph has not been constructed, please call BuildGraphIfNecessary() before trying to thread reads to the graph"));
        }
        let sink = self
            .getReferenceSinkVertex()
            .ok_or_else(|| err("Missing reference sink"))?;
        let stop = if let Some(e) = self.stop {
            e
        } else {
            let v = MultiDeBruijnVertex::newIn(
                ctx,
                &self.graph.graph.objects,
                Rc::from(&b"_"[..]),
                false,
            )?;
            let end = self.graph.graph.addVertex(ctx, v)?;
            let e = self.edgeSet().len();
            let w = MultiSampleEdge::new(false, 1, self.numPruningSamples)?;
            if !self.graph.graph.addEdge(ctx, sink, end, w)? {
                return Err(err("Unable to attach reference stop"));
            }
            self.stop = Some(e);
            e
        };
        let mut forest = Forest::default();
        for (_, seqs) in &self.graph.pending {
            for seq in seqs.iter().filter(|s| !s.isRef) {
                self.threadSequenceForJunctionTree(seq, sink, stop, &mut forest)?;
            }
        }
        self.forest = forest;
        Ok(())
    }
    fn findStartForJunctionThreading(
        &self,
        seq: &SequenceForKmers,
    ) -> HtsResult<Option<(i32, usize)>> {
        for i in seq.start..seq.stop - self.kmerSize {
            if let Some(v) = self.findKmer(&Kmer::new(seq.sequence.clone(), i, self.kmerSize)?) {
                return Ok(Some((i, v)));
            }
        }
        Ok(None)
    }
    fn matchingEdge(&self, v: usize, seq: &SequenceForKmers, i: i32) -> HtsResult<Option<usize>> {
        let base = seq
            .sequence
            .get((i + self.kmerSize - 1) as usize)
            .ok_or_else(|| err("Read ends before k-mer"))?;
        for &e in self.outgoingEdgesOf(v) {
            if self.vertexSet()[self.getEdgeTarget(e)].getSuffix()? == *base {
                return Ok(Some(e));
            }
        }
        Ok(None)
    }
    fn threadSequenceForJunctionTree(
        &self,
        seq: &SequenceForKmers,
        sink: usize,
        stop: usize,
        forest: &mut Forest,
    ) -> HtsResult<()> {
        let Some((first, mut last)) = self.findStartForJunctionThreading(seq)? else {
            return Ok(());
        };
        let end = seq.stop - self.kmerSize;
        let mut lost = false;
        let mut active = Vec::new();
        for i in first + 1..=end {
            let edges = self.outgoingEdgesOf(last);
            let next = if lost {
                self.findKmer(&Kmer::new(seq.sequence.clone(), i, self.kmerSize)?)
            } else if let Some(e) = self.matchingEdge(last, seq, i)? {
                if edges
                    .iter()
                    .any(|&edge| self.incomingEdgesOf(self.getEdgeTarget(edge)).len() > 1)
                {
                    forest.add(last, &mut active);
                }
                if edges.len() != 1 {
                    forest.advance(&mut active, e, false);
                }
                Some(self.getEdgeTarget(e))
            } else if let &[only] = edges {
                // One possible continuation: look ahead one k-mer before accepting
                // a mismatch. A speculative walk must not contribute evidence.
                let target = self.getEdgeTarget(only);
                let mut v = target;
                let mut ok = true;
                for j in i + 1..=end.min(i + self.kmerSize) {
                    let Some(e) = self.matchingEdge(v, seq, j)? else {
                        ok = false;
                        break;
                    };
                    v = self.getEdgeTarget(e);
                }
                ok.then_some(target)
            } else {
                None
            };
            if let Some(v) = next {
                last = v;
                lost = false;
            } else {
                active.clear();
                lost = true;
            }
        }
        if last == sink {
            forest.advance(&mut active, stop, true);
        }
        Ok(())
    }
    pub fn getPathsPresentAsBaseChoiceStrings(
        &self,
        tree: &ThreadingTree,
    ) -> HtsResult<Vec<String>> {
        let mut pending = vec![(tree.root, String::new())];
        let mut out = Vec::new();
        while let Some((id, bases)) = pending.pop() {
            let n = self.node(id);
            if n.hasNoEvidence() {
                out.push(bases);
                continue;
            }
            for &(e, child) in n.getChildrenNodes().iter().rev() {
                let mut s = bases.clone();
                s.push(self.vertexSet()[self.getEdgeTarget(e)].getSuffix()? as char);
                pending.push((child, s));
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn simple_junctions_and_empty_pruning() -> HtsResult<()> {
        // GATK JunctionTreeLinkedDeBruijnGraphUnitTest.testSimpleJunctionTreeExample
        let ctx = &mut GraphContext::default();
        let mut g = JunctionTreeLinkedDeBruijnGraph::new(ctx, 5)?;
        assert!(g.generateJunctionTrees(ctx).is_err());
        for (i, s) in [
            "GGGGAAATTTCCCGGGG",
            "GGGAAATTTCC",
            "GAAATTTCCCGGG",
            "GGAAATGTC",
            "GGAAATGTCCCGGG",
        ]
        .iter()
        .enumerate()
        {
            g.builder()?
                .addSequence(i.to_string(), Rc::from(s.as_bytes()), 1, i == 0)?;
        }
        g.builder()?.buildGraphIfNecessary(ctx)?;
        g.generateJunctionTrees(ctx)?;
        assert_eq!(g.getReadThreadingJunctionTrees(false).count(), 2);
        for k in ["GTCCC", "TTCCC"] {
            let v = g
                .findKmer(&Kmer::new(Rc::from(k.as_bytes()), 0, 5)?)
                .unwrap();
            let t = g.getJunctionTreeForNode(v).unwrap();
            assert_eq!(g.getPathsPresentAsBaseChoiceStrings(t)?, [""]);
        }
        assert_eq!(g.getReadThreadingJunctionTrees(true).count(), 0);
        g.pruneJunctionTrees(1);
        assert_eq!(g.getReadThreadingJunctionTrees(false).count(), 0);
        Ok(())
    }
    #[test]
    fn repeated_reference_edges_keep_all_occurrences() -> HtsResult<()> {
        let ctx = &mut GraphContext::default();
        let mut g = JunctionTreeLinkedDeBruijnGraph::new(ctx, 3)?;
        let seq = "GACACACAGTCA";
        g.builder()?
            .addSequence("ref".into(), Rc::from(seq.as_bytes()), 1, true)?;
        g.builder()?.buildGraphIfNecessary(ctx)?;
        g.postProcessForHaplotypeFinding(ctx)?;
        let p = g.referencePath().unwrap();
        assert_eq!(
            g.getReferenceBytes(p[0], p[p.len() - 1], true, true)?,
            seq.as_bytes()
        );
        assert_eq!(g.linkedReferencePath(p[1], true, None), [p[1], p[0]]);
        assert_eq!(g.linkedReferencePath(p[1], false, None), p[5..]);
        assert!(g
            .edgeSet()
            .iter()
            .any(|e| e.weight.getReferencePathIndexes() == [1, 3]));
        Ok(())
    }
}

impl JunctionTreeLinkedDeBruijnGraph {
    pub(crate) fn writeJunctionTrees(
        &self,
        out: &mut impl std::io::Write,
        graphIndex: usize,
    ) -> std::io::Result<()> {
        // Identity is local to a forest. Avoid collisions across k-mer sizes.
        let name =
            |id: usize| format!("TreadingNode_{:x}", ((graphIndex as u64) << 32) | id as u64);
        for tree in self.getReadThreadingJunctionTrees(false) {
            let root = tree.getRootNode();
            writeln!(
                out,
                "\t{} -> {} [color=blue];",
                self.vertexSet()[tree.vertex],
                name(root)
            )?;
            writeln!(out, "\t{} [shape=point];", name(root))?;
            let mut stack = vec![(root, 0usize)];
            while let Some((parent, i)) = stack.pop() {
                let Some(&(edge, child)) = self.node(parent).getChildrenNodes().get(i) else {
                    continue;
                };
                let sequence = self.vertexSet()[self.getEdgeTarget(edge)]
                    .getAdditionalSequence(false)
                    .map_err(std::io::Error::other)?;
                writeln!(
                    out,
                    "\t{} -> {}[color=blue,label=\"{}\"]; ",
                    name(parent),
                    name(child),
                    self.node(child).getEvidenceCount()
                )?;
                writeln!(
                    out,
                    "\t{} [label=\"{}\",shape=plaintext]",
                    name(child),
                    String::from_utf8_lossy(sequence)
                )?;
                stack.push((parent, i + 1));
                stack.push((child, 0));
            }
        }
        Ok(())
    }
}

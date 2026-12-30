//! Partial haplotypes that carry the active evidence at every merge they crossed.
#![allow(non_snake_case)]
use crate::{
    base_vertex::GraphContext,
    failure::{Failure, HtsResult},
    junction_tree_linked_de_bruijn_graph::{
        JunctionTreeLinkedDeBruijnGraph as Graph, ThreadingTree,
    },
    k_best_haplotype::KBestHaplotype,
    path::Path,
};
use std::{collections::HashSet, ops::Deref};

#[derive(Default, Clone)]
struct JunctionTreeManager {
    visited: HashSet<usize>,
    active: Vec<usize>,
}
impl JunctionTreeManager {
    fn traverseEdgeForAllTrees(&mut self, g: &Graph, e: usize) {
        self.active.retain_mut(|n| {
            let Some(child) = g.node(*n).child(e) else {
                return false;
            };
            *n = child;
            !g.node(child).hasNoEvidence()
        });
    }
    fn removeEmptyNodes(&mut self, g: &Graph) {
        self.active.retain(|&n| total(g, n) > 0);
    }
}
fn total(g: &Graph, n: usize) -> i32 {
    g.node(n)
        .getChildrenNodes()
        .iter()
        .fold(0i32, |sum, &(_, id)| {
            sum.wrapping_add(g.node(id).getEvidenceCount())
        })
}
pub struct JTBestHaplotype<'g> {
    path: Path<'g>,
    graph: &'g Graph,
    score: f64,
    trees: JunctionTreeManager,
    decisions: i32,
    poor: bool,
}
impl<'g> Deref for JTBestHaplotype<'g> {
    type Target = Path<'g>;
    fn deref(&self) -> &Self::Target {
        &self.path
    }
}
impl<'g> JTBestHaplotype<'g> {
    pub fn new(initial: usize, graph: &'g Graph) -> Self {
        Self {
            path: Path::new(initial, graph),
            graph,
            score: 0.,
            trees: Default::default(),
            decisions: 0,
            poor: false,
        }
    }
    pub fn score(&self) -> f64 {
        self.score
    }
    // The inherited KBestHaplotype flag starts false, including for a reference path.
    pub fn isReference(&self) -> bool {
        false
    }
    pub fn haplotype(&self) -> HtsResult<crate::haplotype_native::Haplotype> {
        let mut h = crate::haplotype_native::Haplotype::new(&self.getBases()?, self.isReference())?;
        h.setScore(self.score);
        Ok(h)
    }
    pub fn isWasPoorlyRecovered(&self) -> bool {
        self.poor
    }
    pub fn setWasPoorlyRecovered(&mut self, value: bool) {
        self.poor = value;
    }
    pub fn getDecisionEdgesTakenSinceLastJunctionTreeEvidence(&self) -> i32 {
        self.decisions
    }
    pub fn hasJunctionTreeEvidence(&self) -> bool {
        !self.trees.active.is_empty()
    }
    pub fn wasLastEdgeFollowedBasedOnJTEvidence(&self) -> bool {
        self.decisions == 0
    }
    pub fn markTreesAsVisited(&mut self, trees: &[ThreadingTree]) {
        self.trees
            .visited
            .extend(trees.iter().map(ThreadingTree::getRootNode));
    }
    pub fn addJunctionTree(&mut self, tree: &'g ThreadingTree) {
        let n = tree.getRootNode();
        if !self.graph.node(n).hasNoEvidence() && self.trees.visited.insert(n) {
            self.trees.active.push(n);
            self.decisions = 0;
        }
    }
    pub fn hasStoppingEvidence(&mut self, threshold: i32) -> bool {
        self.trees.removeEmptyNodes(self.graph);
        for &n in &self.trees.active {
            if self
                .graph
                .node(n)
                .getChildrenNodes()
                .iter()
                .any(|&(_, child)| self.graph.node(child).isSymbolicEnd())
            {
                return true;
            }
            if total(self.graph, n) >= threshold {
                return false;
            }
        }
        true
    }
    pub(crate) fn extend(&self, chain: &[usize], penalty: f64) -> HtsResult<Self> {
        let mut edges = Vec::with_capacity(self.getEdges().len() + chain.len());
        edges.extend_from_slice(self.getEdges());
        let mut last = self.getLastVertex();
        for &e in chain {
            let edge = self
                .graph
                .edgeSet()
                .get(e)
                .ok_or_else(|| Failure(3, "Missing path edge".into()))?;
            if edge.source != last {
                return Err(Failure(3, "Edges added to path must be contiguous.".into()));
            }
            last = edge.target;
            edges.push(e);
        }
        Ok(Self {
            graph: self.graph,
            path: Path::fromEdges(edges, last, self.graph),
            score: self.score + penalty,
            trees: self.trees.clone(),
            decisions: if self.hasJunctionTreeEvidence() {
                0
            } else {
                self.decisions
            },
            poor: false,
        })
    }
    fn choose(
        &self,
        ctx: &mut GraphContext,
        chain: &[usize],
        edge: usize,
        count: i32,
        sum: i32,
        from_tree: bool,
    ) -> HtsResult<Self> {
        let penalty = KBestHaplotype::computeLogPenaltyScore(ctx, count, sum)?;
        let mut path = chain.to_vec();
        path.push(edge);
        let mut next = self.extend(&path, penalty)?;
        next.trees.traverseEdgeForAllTrees(self.graph, edge);
        next.decisions = if from_tree {
            0
        } else {
            self.decisions.wrapping_add(1)
        };
        Ok(next)
    }
    pub fn getApplicableNextEdgesBasedOnJunctionTrees(
        &mut self,
        ctx: &mut GraphContext,
        chain: &[usize],
        outgoing: &[usize],
        threshold: i32,
    ) -> HtsResult<Vec<Self>> {
        let g = self.graph;
        let mut used = HashSet::new();
        let mut out = Vec::new();
        self.trees.removeEmptyNodes(g);
        // Keep the oldest support for each choice. An underpowered older tree
        // can illuminate a branch without excluding those seen by younger trees.
        for &id in &self.trees.active {
            let sum = total(g, id);
            for &(e, child) in g.node(id).getChildrenNodes() {
                if !outgoing.contains(&e) {
                    return Err(Failure(3,"While constructing graph, there was an incongruity between a JunctionTree edge and the edge present on graph traversal".into()));
                }
                let value = g.node(child);
                if !value.isSymbolicEnd() && used.insert(e) {
                    out.push(self.choose(ctx, chain, e, value.getEvidenceCount(), sum, true)?);
                }
            }
            if sum >= threshold {
                return Ok(out);
            }
        }
        let sum = outgoing.iter().fold(0i32, |s, &e| {
            s.wrapping_add(g.edgeSet()[e].weight.getMultiplicity())
        });
        if sum != 0 {
            for &e in outgoing {
                let w = &g.edgeSet()[e].weight;
                let count = w.getMultiplicity();
                if used.contains(&e) || count == 0 {
                    continue;
                }
                if w.isRef() && count == 1 && (!used.is_empty() || outgoing.len() >= 2) {
                    continue;
                }
                out.push(self.choose(ctx, chain, e, count, sum, false)?);
            }
        }
        Ok(out)
    }
}

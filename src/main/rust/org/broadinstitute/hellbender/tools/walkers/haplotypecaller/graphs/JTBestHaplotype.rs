//! A candidate path through a junction-tree assembly. Vertices, edges and tree
//! nodes are handles in the immutable assembly, including the symbolic end.
#![allow(non_snake_case)]

use crate::{
    base_vertex::GraphContext,
    failure::{Failure, HtsResult},
    junction_tree_linked_de_bruijn_graph::{
        JunctionTreeLinkedDeBruijnGraph as Graph, ThreadingTree,
    },
    k_best_haplotype::KBestHaplotype,
};
use std::collections::HashSet;

#[derive(Default, Clone)]
struct JunctionTreeManager {
    visitedTrees: HashSet<usize>,
    activeNodes: Vec<usize>,
}

fn getTotalOutForBranch(graph: &Graph, node: usize) -> i32 {
    graph.node(node).childEntries().iter().fold(0i32, |sum, &(_, child)| {
        sum.wrapping_add(graph.node(child).getEvidenceCount())
    })
}

impl JunctionTreeManager {
    fn addJunctionTree(&mut self, graph: &Graph, tree: &ThreadingTree) -> bool {
        let root = tree.getRootNode();
        if graph.node(root).hasNoEvidence() || !self.visitedTrees.insert(root) {
            return false;
        }
        self.activeNodes.push(root);
        true
    }

    fn traverseEdgeForAllTrees(&mut self, graph: &Graph, edgeTaken: usize) {
        self.activeNodes.retain_mut(|node| {
            if let Some(child) = graph.node(*node).getNode(edgeTaken) {
                *node = child;
                !graph.node(child).hasNoEvidence()
            } else {
                false
            }
        });
    }

    fn removeEmptyNodes(&mut self, graph: &Graph) {
        self.activeNodes.retain(|&id| getTotalOutForBranch(graph, id) > 0);
    }
}

#[derive(Clone)]
pub struct JTBestHaplotype<'g> {
    graph: &'g Graph,
    initialVertex: usize,
    edgesInOrder: Vec<usize>,
    score: f64,
    junctionTreeManager: JunctionTreeManager,
    decisionEdgesTakenSinceLastJunctionTreeEvidence: i32,
    wasPoorlyRecovered: bool,
}

impl<'g> JTBestHaplotype<'g> {
    pub fn new(initialVertex: usize, graph: &'g Graph) -> HtsResult<Self> {
        if initialVertex >= graph.vertexSet().len() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Vertex must be part of graph".into()));
        }
        Ok(Self {
            graph,
            initialVertex,
            edgesInOrder: Vec::new(),
            score: 0.0,
            junctionTreeManager: JunctionTreeManager::default(),
            decisionEdgesTakenSinceLastJunctionTreeEvidence: 0,
            wasPoorlyRecovered: false,
        })
    }

    // Both Java constructors extend the prior path. Keep the branch edge
    // separate from the cached chain so the chain need not be copied twice.
    pub(crate) fn extend(
        &self,
        chain: &[usize],
        branch: Option<usize>,
        edgePenalty: f64,
    ) -> HtsResult<Self> {
        if chain.is_empty() && branch.is_none() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Edge cannot be null".into()));
        }
        let mut edges = Vec::with_capacity(self.edgesInOrder.len() + chain.len() + usize::from(branch.is_some()));
        edges.extend_from_slice(&self.edgesInOrder);
        let mut vertex = self.getLastVertex();
        for edge in chain.iter().copied().chain(branch) {
            let value = self.graph.edgeSet().get(edge).ok_or_else(|| {
                Failure(3, "java.lang.IllegalArgumentException: Graph must contain edge".into())
            })?;
            if value.source != vertex {
                return Err(Failure(3, "java.lang.IllegalStateException: Edges added to path must be contiguous.".into()));
            }
            vertex = value.target;
            edges.push(edge);
        }
        Ok(Self {
            graph: self.graph,
            initialVertex: self.initialVertex,
            edgesInOrder: edges,
            score: self.score + edgePenalty,
            junctionTreeManager: self.junctionTreeManager.clone(),
            decisionEdgesTakenSinceLastJunctionTreeEvidence: if self.hasJunctionTreeEvidence() {
                0
            } else {
                self.decisionEdgesTakenSinceLastJunctionTreeEvidence
            },
            wasPoorlyRecovered: false,
        })
    }

    pub fn extendChain(&self, edgesToExtend: &[usize], edgePenalty: f64) -> HtsResult<Self> {
        self.extend(edgesToExtend, None, edgePenalty)
    }

    fn followDecision(
        &self,
        env: &mut GraphContext,
        chain: &[usize],
        edge: usize,
        edgeMultiplicity: i32,
        totalOutgoingMultiplicity: i32,
        thisPathBasedOnJT: bool,
    ) -> HtsResult<Self> {
        let penalty = KBestHaplotype::computeLogPenaltyScore(env, edgeMultiplicity, totalOutgoingMultiplicity)?;
        let mut path = self.extend(chain, Some(edge), penalty)?;
        path.junctionTreeManager.traverseEdgeForAllTrees(self.graph, edge);
        path.decisionEdgesTakenSinceLastJunctionTreeEvidence = if thisPathBasedOnJT {
            0
        } else {
            self.decisionEdgesTakenSinceLastJunctionTreeEvidence.wrapping_add(1)
        };
        Ok(path)
    }

    pub fn hasJunctionTreeEvidence(&self) -> bool {
        !self.junctionTreeManager.activeNodes.is_empty()
    }

    pub fn wasLastEdgeFollowedBasedOnJTEvidence(&self) -> bool {
        self.decisionEdgesTakenSinceLastJunctionTreeEvidence == 0
    }

    pub fn hasStoppingEvidence(&mut self, weightThreshold: i32) -> bool {
        self.junctionTreeManager.removeEmptyNodes(self.graph);
        for &node in &self.junctionTreeManager.activeNodes {
            if self.graph.node(node).childEntries().iter().any(|&(_, child)| self.graph.node(child).isSymbolicEnd()) {
                return true;
            }
            if getTotalOutForBranch(self.graph, node) >= weightThreshold {
                return false;
            }
        }
        true
    }

    pub fn markTreesAsVisited<'a>(&mut self, trees: impl IntoIterator<Item = &'a ThreadingTree>) {
        self.junctionTreeManager.visitedTrees.extend(trees.into_iter().map(ThreadingTree::getRootNode));
    }

    pub fn getApplicableNextEdgesBasedOnJunctionTrees(
        &mut self,
        env: &mut GraphContext,
        chain: &[usize],
        outgoingEdges: &[usize],
        weightThreshold: i32,
    ) -> HtsResult<Vec<Self>> {
        let mut accounted = HashSet::new();
        let mut output = Vec::new();
        self.junctionTreeManager.removeEmptyNodes(self.graph);
        for &node in &self.junctionTreeManager.activeNodes {
            let totalOut = getTotalOutForBranch(self.graph, node);
            for &(edge, child) in self.graph.childrenForDecision(node, outgoingEdges, &accounted)? {
                if !outgoingEdges.contains(&edge) {
                    return Err(Failure(3, "org.broadinstitute.hellbender.exceptions.GATKException: While constructing graph, there was an incongruity between a JunctionTree edge and the edge present on graph traversal".into()));
                }
                let child = self.graph.node(child);
                if !child.isSymbolicEnd() && accounted.insert(edge) {
                    output.push(self.followDecision(env, chain, edge, child.getEvidenceCount(), totalOut, true)?);
                }
            }
            if totalOut >= weightThreshold {
                return Ok(output);
            }
        }
        let total = outgoingEdges.iter().fold(0i32, |sum, &e| {
            sum.wrapping_add(self.graph.edgeSet()[e].weight.getMultiplicity())
        });
        if total != 0 {
            for &edge in outgoingEdges {
                let value = &self.graph.edgeSet()[edge];
                if accounted.contains(&edge) || value.weight.getMultiplicity() == 0 {
                    continue;
                }
                if value.weight.isRef() && value.weight.getMultiplicity() == 1 && !(accounted.is_empty() && outgoingEdges.len() < 2) {
                    continue;
                }
                output.push(self.followDecision(env, chain, edge, value.weight.getMultiplicity(), total, false)?);
            }
        }
        Ok(output)
    }

    pub fn addJunctionTree(&mut self, tree: &ThreadingTree) {
        if self.junctionTreeManager.addJunctionTree(self.graph, tree) {
            self.decisionEdgesTakenSinceLastJunctionTreeEvidence = 0;
        }
    }

    pub fn getDecisionEdgesTakenSinceLastJunctionTreeEvidence(&self) -> i32 {
        self.decisionEdgesTakenSinceLastJunctionTreeEvidence
    }

    pub fn isWasPoorlyRecovered(&self) -> bool {
        self.wasPoorlyRecovered
    }

    pub fn setWasPoorlyRecovered(&mut self, value: bool) {
        self.wasPoorlyRecovered = value;
    }

    pub fn score(&self) -> f64 {
        self.score
    }

    pub fn isReference(&self) -> bool {
        // KBestHaplotype uses &= with the default false field in each constructor.
        false
    }

    pub fn getGraph(&self) -> &'g Graph {
        self.graph
    }

    pub fn getEdges(&self) -> &[usize] {
        &self.edgesInOrder
    }

    pub fn getFirstVertex(&self) -> usize {
        self.initialVertex
    }

    pub fn getLastVertex(&self) -> usize {
        self.edgesInOrder.last().map_or(self.initialVertex, |&e| self.graph.edgeSet()[e].target)
    }

    pub fn getVertices(&self) -> impl Iterator<Item = usize> + '_ {
        std::iter::once(self.initialVertex).chain(self.edgesInOrder.iter().map(|&e| self.graph.edgeSet()[e].target))
    }

    pub fn containsVertex(&self, vertex: usize) -> bool {
        self.getVertices().any(|v| v == vertex)
    }

    pub fn getBases(&self) -> Vec<u8> {
        let first = self.graph.vertexSet()[self.initialVertex].getSequence();
        let mut bases = Vec::with_capacity(first.len() + self.edgesInOrder.len());
        bases.extend_from_slice(first);
        for vertex in self.getVertices().skip(1) {
            // fromAssembly validates nonempty kmers. The end marker is one byte.
            bases.push(*self.graph.vertexSet()[vertex].getSequence().last().expect("nonempty kmer"));
        }
        bases
    }

    #[cfg(feature = "jvm-free")]
    pub fn haplotype(&self) -> HtsResult<crate::haplotype_native::Haplotype> {
        let mut value = crate::haplotype_native::Haplotype::new(&self.getBases(), self.isReference())?;
        value.setScore(self.score);
        Ok(value)
    }
}

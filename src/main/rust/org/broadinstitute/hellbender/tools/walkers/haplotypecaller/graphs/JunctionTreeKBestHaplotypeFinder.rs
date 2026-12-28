//! Junction-tree path search over a previously built, ordered assembly.
#![allow(non_snake_case)]

use crate::{
    base_vertex::GraphContext,
    failure::{Failure, HtsResult},
    jt_best_haplotype::JTBestHaplotype as Path,
    junction_tree_linked_de_bruijn_graph::JunctionTreeLinkedDeBruijnGraph as Graph,
    tranche::doubleCompare,
};
use std::{
    cmp::Ordering,
    collections::{HashMap, HashSet, VecDeque},
};

pub const DEFAULT_MAX_UPSTREAM_REFERENCE_JUMP_TO_ALLOW: i32 = 40;
pub const DEFAULT_NUM_UPSTREAM_REFERENCE_EDGES_TO_TOLERATE: i32 = 10;
pub const DEFAULT_OUTGOING_JT_EVIDENCE_THRESHOLD_TO_BELEIVE: i32 = 3;
pub const DEFAULT_MINIMUM_WEIGHT_FOR_JT_BRANCH_TO_NOT_BE_PRUNED: i32 = 1;
pub const DEFAULT_MAX_ACCEPTABLE_DECISION_EDGES_WITHOUT_JT_GUIDANCE: i32 = 5;
pub const DEFAULT_MAX_ACCEPTABLE_REPETITIONS_OF_A_KMER_IN_A_PATH: usize = 1;
pub const DEFAULT_MAX_PATHS_TO_CONSIDER_WITHOUT_RESULT: usize = 1000;
pub const DEFAULT_MAX_PATHS_TO_EVER_CONSIDER: usize = 10000;

pub struct JunctionTreeKBestHaplotypeFinder<'g> {
    graph: &'g Graph,
    sources: Vec<usize>,
    sinks: Vec<usize>,
    graphKmerChainCache: HashMap<usize, Vec<usize>>,
    junctionTreeEvidenceWeightThreshold: i32,
    experimentalEndRecoveryMode: bool,
}

// Java PriorityQueue chooses its left child on equal scores and does not
// promote an equal replacement. A binary heap with different ties can change
// the returned set when the caller stops at a fixed number of haplotypes.
struct PathQueue<'g>(Vec<Path<'g>>);

impl<'g> PathQueue<'g> {
    fn add(&mut self, path: Path<'g>) {
        let mut index = self.0.len();
        self.0.push(path);
        while index > 0 {
            let parent = (index - 1) / 2;
            if doubleCompare(self.0[index].score(), self.0[parent].score()) != Ordering::Greater {
                break;
            }
            self.0.swap(index, parent);
            index = parent;
        }
    }

    fn poll(&mut self) -> Option<Path<'g>> {
        if self.0.is_empty() {
            return None;
        }
        let top = self.0.swap_remove(0);
        let mut index = 0;
        while index < self.0.len() / 2 {
            let mut child = index * 2 + 1;
            if child + 1 < self.0.len()
                && doubleCompare(self.0[child + 1].score(), self.0[child].score()) == Ordering::Greater
            {
                child += 1;
            }
            if doubleCompare(self.0[child].score(), self.0[index].score()) != Ordering::Greater {
                break;
            }
            self.0.swap(index, child);
            index = child;
        }
        Some(top)
    }
}

fn repeated(path: &Path<'_>, vertex: usize) -> bool {
    path.getVertices().filter(|&v| v == vertex)
        .nth(DEFAULT_MAX_ACCEPTABLE_REPETITIONS_OF_A_KMER_IN_A_PATH).is_some()
}

impl<'g> JunctionTreeKBestHaplotypeFinder<'g> {
    pub fn new(graph: &'g Graph, source: usize, sink: usize) -> HtsResult<Self> {
        Self::withOptions(graph, vec![source], vec![sink], DEFAULT_OUTGOING_JT_EVIDENCE_THRESHOLD_TO_BELEIVE, true)
    }

    pub fn fromGraph(graph: &'g Graph) -> HtsResult<Self> {
        Self::new(graph, graph.getReferenceSourceVertex(), graph.getReferenceSinkVertex())
    }

    pub fn withOptions(
        graph: &'g Graph,
        mut sources: Vec<usize>,
        mut sinks: Vec<usize>,
        _branchWeightThreshold: i32,
        experimentalEndRecoveryMode: bool,
    ) -> HtsResult<Self> {
        for (role, vertices) in [("source", &mut sources), ("sink", &mut sinks)] {
            if vertices.iter().any(|&v| v >= graph.vertexSet().len()) {
                return Err(Failure(3, format!("java.lang.IllegalArgumentException: {role} does not belong to the graph")));
            }
            let mut seen = HashSet::new();
            vertices.retain(|&v| seen.insert(v));
        }
        Ok(Self {
            graph,
            sources,
            sinks,
            graphKmerChainCache: HashMap::new(),
            // In GATK 4.7 the constructor validates this field, but never
            // assigns the supplied branchWeightThreshold to it.
            junctionTreeEvidenceWeightThreshold: DEFAULT_OUTGOING_JT_EVIDENCE_THRESHOLD_TO_BELEIVE,
            experimentalEndRecoveryMode,
        })
    }

    pub fn getGraph(&self) -> &'g Graph {
        self.graph
    }

    pub fn keepCycles(&self) -> bool {
        true
    }

    pub fn findBestHaplotypes(
        &mut self,
        env: &mut GraphContext,
        maxNumberOfHaplotypes: i32,
    ) -> HtsResult<Vec<Path<'g>>> {
        let graph = self.graph;
        let sinks = &self.sinks;
        let threshold = self.junctionTreeEvidenceWeightThreshold;
        let mut pivotal = if self.experimentalEndRecoveryMode {
            self.createMapOfPivotalEdgesInTopologicalOrder()
        } else {
            VecDeque::new()
        };
        let mut unvisited: HashSet<_> = pivotal.iter().copied().collect();
        let mut result = Vec::new();
        let mut queue = PathQueue(Vec::new());
        for &source in &self.sources {
            queue.add(Path::new(source, graph)?);
        }
        while result.len() < maxNumberOfHaplotypes.max(0) as usize {
            let limit = if result.is_empty() {
                DEFAULT_MAX_PATHS_TO_CONSIDER_WITHOUT_RESULT
            } else {
                DEFAULT_MAX_PATHS_TO_EVER_CONSIDER
            };
            if queue.0.len() > limit {
                break;
            }
            let Some(mut path) = queue.poll() else {
                let Some(edge) = pivotal.pop_front() else { break };
                if unvisited.remove(&edge) {
                    self.enqueueNextPivotalEdge(edge, &result, &mut queue)?;
                }
                continue;
            };
            if path.getDecisionEdgesTakenSinceLastJunctionTreeEvidence()
                > DEFAULT_MAX_ACCEPTABLE_DECISION_EDGES_WITHOUT_JT_GUIDANCE
            {
                continue;
            }
            let start = path.getLastVertex();
            let chain = self.graphKmerChainCache.entry(start).or_insert_with(|| {
                let mut chain = Vec::new();
                let mut vertex = start;
                let mut seen = HashSet::new();
                while let &[edge] = graph.outgoingEdgesOf(vertex) {
                    if graph.getJunctionTreeForNode(vertex).is_some()
                        || sinks.contains(&vertex) || !seen.insert(edge)
                    {
                        break;
                    }
                    chain.push(edge);
                    vertex = graph.edgeSet()[edge].target;
                }
                chain
            });
            let vertex = chain.last().map_or(start, |&e| graph.edgeSet()[e].target);
            let outgoing = graph.outgoingEdgesOf(vertex);
            if let Some(tree) = graph.getJunctionTreeForNode(vertex) {
                path.addJunctionTree(tree);
            }
            if sinks.contains(&vertex) && path.hasStoppingEvidence(threshold) {
                if !self.sources.contains(&path.getFirstVertex()) {
                    return Err(Failure(3, "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: It looks like we have tried to merge a haplotype to the output that does not start on the reference source. This should not have happened".into()));
                }
                // The Java finder removes only edges of the unextended path
                // and continues exploring any outgoing branches at this sink.
                for &e in path.getEdges() {
                    unvisited.remove(&e);
                }
                result.push(if chain.is_empty() {
                    path.clone()
                } else {
                    path.extendChain(chain, 0.0)?
                });
            }
            if outgoing.len() > 1 {
                for next in path.getApplicableNextEdgesBasedOnJunctionTrees(env, chain, outgoing, threshold)? {
                    if next.hasJunctionTreeEvidence() || next.wasLastEdgeFollowedBasedOnJTEvidence()
                        || !repeated(&next, next.getLastVertex())
                    {
                        queue.add(next);
                    }
                }
            } else if let &[edge] = outgoing {
                if path.hasJunctionTreeEvidence() || !repeated(&path, vertex) {
                    queue.add(path.extend(chain, Some(edge), 0.0)?);
                }
            }
        }
        Ok(result)
    }

    fn enqueueNextPivotalEdge(
        &self,
        edge: usize,
        result: &[Path<'g>],
        queue: &mut PathQueue<'g>,
    ) -> HtsResult<()> {
        let graph = self.graph;
        let split = graph.edgeSet()[edge].source;
        // Stream.max retains the first candidate on equal scores.
        let mut best: Option<&Path<'g>> = None;
        for path in result {
            if path.containsVertex(split)
                && best.is_none_or(|current| doubleCompare(path.score(), current.score()) == Ordering::Greater)
            {
                best = Some(path);
            }
        }
        if let Some(path) = best {
            if let Some(last) = path.getEdges().iter().rposition(|&e| graph.edgeSet()[e].target == split) {
                let mut recovered = Path::new(path.getFirstVertex(), graph)?
                    .extend(&path.getEdges()[..=last], Some(edge), path.score())?;
                let passed: Vec<_> = recovered.getVertices().filter_map(|v| graph.getJunctionTreeForNode(v)).collect();
                recovered.markTreesAsVisited(passed);
                queue.add(recovered);
            }
        }
        Ok(())
    }

    fn createMapOfPivotalEdgesInTopologicalOrder(&self) -> VecDeque<usize> {
        let graph = self.graph;
        let mut visited = HashSet::new();
        let mut pivots = VecDeque::new();
        let mut queue = Vec::new();
        for &source in &self.sources {
            queue.extend_from_slice(graph.outgoingEdgesOf(source));
        }
        while !queue.is_empty() {
            // TinyEdgeHelper assigns score = score() instead of its i argument.
            // All priorities are therefore equal. The Java heap moves its last
            // element to the root without any further sifting.
            let edge = queue.swap_remove(0);
            let outgoing = graph.outgoingEdgesOf(graph.edgeSet()[edge].target);
            for &next in outgoing {
                if visited.insert(next) {
                    let item = &graph.edgeSet()[next];
                    if outgoing.len() > 1 && !(item.weight.isRef() && item.weight.getMultiplicity() == 1) {
                        pivots.push_back(next);
                    }
                    queue.push(next);
                }
            }
        }
        pivots
    }
}

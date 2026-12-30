//! Score-ordered search over linked read-threading graphs, including cycles.
#![allow(non_snake_case)]
use crate::{
    base_vertex::GraphContext,
    failure::{Failure, HtsResult},
    jt_best_haplotype::JTBestHaplotype as Candidate,
    junction_tree_linked_de_bruijn_graph::JunctionTreeLinkedDeBruijnGraph as Graph,
    tranche::doubleCompare,
};
use std::collections::{HashMap, HashSet, VecDeque};

// PriorityQueue in the reference implementation keeps the left child on ties
// and does not bubble a new equal key above its parent. Order matters when
// the path limit cuts through a group with the same score.
struct Queue<'g>(Vec<Candidate<'g>>);
impl<'g> Queue<'g> {
    fn push(&mut self, x: Candidate<'g>) {
        let mut i = self.0.len();
        self.0.push(x);
        while i > 0 {
            let p = (i - 1) / 2;
            if !self.higher(i, p) {
                break;
            }
            self.0.swap(i, p);
            i = p;
        }
    }
    fn higher(&self, i: usize, j: usize) -> bool {
        doubleCompare(self.0[i].score(), self.0[j].score()).is_gt()
    }
    fn pop(&mut self) -> Option<Candidate<'g>> {
        if self.0.is_empty() {
            return None;
        }
        let next = self.0.swap_remove(0);
        let mut i = 0;
        while i < self.0.len() / 2 {
            let mut c = 2 * i + 1;
            if c + 1 < self.0.len() && self.higher(c + 1, c) {
                c += 1;
            }
            if !self.higher(c, i) {
                break;
            }
            self.0.swap(i, c);
            i = c;
        }
        Some(next)
    }
}
pub struct JunctionTreeKBestHaplotypeFinder<'g> {
    graph: &'g Graph,
    sources: Vec<usize>,
    sinks: Vec<usize>,
    threshold: i32,
    recover: bool,
}
impl<'g> JunctionTreeKBestHaplotypeFinder<'g> {
    pub const DEFAULT_MINIMUM_WEIGHT_FOR_JT_BRANCH_TO_NOT_BE_PRUNED: i32 = 1;
    pub const DEFAULT_OUTGOING_JT_EVIDENCE_THRESHOLD_TO_BELEIVE: i32 = 3;
    pub const DEFAULT_MAX_ACCEPTABLE_DECISION_EDGES_WITHOUT_JT_GUIDANCE: i32 = 5;
    pub const DEFAULT_MAX_PATHS_TO_CONSIDER_WITHOUT_RESULT: usize = 1000;
    pub const DEFAULT_MAX_PATHS_TO_EVER_CONSIDER: usize = 10000;
    pub fn new(graph: &'g Graph) -> HtsResult<Self> {
        let start = graph
            .getReferenceSourceVertex()
            .ok_or_else(|| Failure(3, "Missing reference source".into()))?;
        let end = graph
            .getReferenceSinkVertex()
            .ok_or_else(|| Failure(3, "Missing reference sink".into()))?;
        Self::withEndpoints(graph, vec![start], vec![end], true)
    }
    pub fn withEndpoints(
        graph: &'g Graph,
        sources: Vec<usize>,
        sinks: Vec<usize>,
        recover: bool,
    ) -> HtsResult<Self> {
        if sources.is_empty()
            || sinks.is_empty()
            || sources
                .iter()
                .chain(&sinks)
                .any(|&v| v >= graph.vertexSet().len())
        {
            return Err(Failure(
                3,
                "Invalid source or sink for junction traversal".into(),
            ));
        }
        Ok(Self {
            graph,
            sources,
            sinks,
            recover,
            threshold: Self::DEFAULT_OUTGOING_JT_EVIDENCE_THRESHOLD_TO_BELEIVE,
        })
    }
    pub fn keepCycles(&self) -> bool {
        true
    }
    pub fn setJunctionTreeEvidenceWeightThreshold(&mut self, n: i32) -> HtsResult<&mut Self> {
        if n <= 0 {
            return Err(Failure(
                3,
                "Pruning Weight Threshold must be a positive number greater than 0".into(),
            ));
        }
        self.threshold = n;
        Ok(self)
    }
    pub fn createMapOfPivotalEdgesInTopologicalOrder(&self) -> VecDeque<usize> {
        let g = self.graph;
        let mut visited = HashSet::new();
        let mut output = VecDeque::new();
        let mut work: Vec<usize> = self
            .sources
            .iter()
            .flat_map(|&s| g.outgoingEdgesOf(s))
            .copied()
            .collect();
        // In 4.7 TinyEdgeHelper sets its score to score() in its constructor.
        // All keys are zero, so Java removes the head and replaces it with the tail.
        while !work.is_empty() {
            let e = work.swap_remove(0);
            let edges = g.outgoingEdgesOf(g.getEdgeTarget(e));
            for &next in edges {
                if !visited.insert(next) {
                    continue;
                }
                let w = &g.edgeSet()[next].weight;
                if edges.len() > 1 && !(w.isRef() && w.getMultiplicity() == 1) {
                    output.push_back(next);
                }
                work.push(next);
            }
        }
        output
    }
    fn enqueueNextPivotalEdge(
        &self,
        e: usize,
        done: &[Candidate<'g>],
        q: &mut Queue<'g>,
    ) -> HtsResult<()> {
        let g = self.graph;
        let split = g.getEdgeSource(e);
        let best = done
            .iter()
            .filter(|p| p.containsVertex(split))
            .reduce(|a, b| {
                if doubleCompare(a.score(), b.score()).is_lt() {
                    b
                } else {
                    a
                }
            });
        if let Some(path) = best {
            if let Some(i) = path
                .getEdges()
                .iter()
                .rposition(|&edge| g.getEdgeTarget(edge) == split)
            {
                let mut prefix = path.getEdges()[..=i].to_vec();
                prefix.push(e);
                let mut new_path =
                    Candidate::new(path.getFirstVertex(), g).extend(&prefix, path.score())?;
                let crossed: Vec<_> = new_path
                    .getVertices()
                    .filter_map(|v| g.getJunctionTreeForNode(v).copied())
                    .collect();
                new_path.markTreesAsVisited(&crossed);
                q.push(new_path);
            }
        }
        Ok(())
    }
    fn chain(&self, start: usize) -> (Vec<usize>, usize) {
        let mut v = start;
        let g = self.graph;
        let mut edges = Vec::new();
        let mut seen = HashSet::new();
        while !self.sinks.contains(&v) && g.getJunctionTreeForNode(v).is_none() {
            let &[e] = g.outgoingEdgesOf(v) else {
                break;
            };
            if !seen.insert(e) {
                break;
            }
            edges.push(e);
            v = g.getEdgeTarget(e);
        }
        (edges, v)
    }
    pub fn findBestHaplotypes(
        &self,
        ctx: &mut GraphContext,
        max: i32,
    ) -> HtsResult<Vec<Candidate<'g>>> {
        let g = self.graph;
        let mut todo = if self.recover {
            self.createMapOfPivotalEdgesInTopologicalOrder()
        } else {
            VecDeque::new()
        };
        let mut q = Queue(vec![]);
        let mut done = vec![];
        for &v in &self.sources {
            q.push(Candidate::new(v, g));
        }
        let mut chains = HashMap::new();
        while done.len() < max.max(0) as usize {
            let limit = if done.is_empty() {
                Self::DEFAULT_MAX_PATHS_TO_CONSIDER_WITHOUT_RESULT
            } else {
                Self::DEFAULT_MAX_PATHS_TO_EVER_CONSIDER
            };
            if q.0.len() > limit {
                break;
            }
            let Some(mut p) = q.pop() else {
                let Some(edge) = todo.pop_front() else { break };
                self.enqueueNextPivotalEdge(edge, &done, &mut q)?;
                continue;
            };
            if p.getDecisionEdgesTakenSinceLastJunctionTreeEvidence()
                > Self::DEFAULT_MAX_ACCEPTABLE_DECISION_EDGES_WITHOUT_JT_GUIDANCE
            {
                continue;
            }
            let start = p.getLastVertex();
            let (chain, v) = chains.entry(start).or_insert_with(|| self.chain(start));
            let v = *v;
            if let Some(tree) = g.getJunctionTreeForNode(v) {
                p.addJunctionTree(tree);
            }
            if self.sinks.contains(&v) && p.hasStoppingEvidence(self.threshold) {
                if !self.sources.contains(&p.getFirstVertex()) {
                    return Err(Failure(
                        3,
                        "Haplotype does not start on the reference source".into(),
                    ));
                }
                done.push(p.extend(chain, 0.0)?);
                if !todo.is_empty() {
                    let used: HashSet<usize> = p.getEdges().iter().copied().collect();
                    todo.retain(|e| !used.contains(e));
                }
            }
            match g.outgoingEdgesOf(v) {
                [] => {}
                &[only] => {
                    if p.hasJunctionTreeEvidence()
                        || p.getVertices().filter(|&x| x == v).take(2).count() <= 1
                    {
                        let mut path = chain.clone();
                        path.push(only);
                        q.push(p.extend(&path, 0.0)?);
                    }
                }
                choices => {
                    for next in p.getApplicableNextEdgesBasedOnJunctionTrees(
                        ctx,
                        chain,
                        choices,
                        self.threshold,
                    )? {
                        if next.hasJunctionTreeEvidence()
                            || next.wasLastEdgeFollowedBasedOnJTEvidence()
                            || next
                                .getVertices()
                                .filter(|&x| x == next.getLastVertex())
                                .take(2)
                                .count()
                                <= 1
                        {
                            q.push(next);
                        }
                    }
                }
            }
        }
        Ok(done)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use std::rc::Rc;
    fn build(
        ctx: &mut GraphContext,
        k: i32,
        reference: &str,
        reads: impl Iterator<Item = String>,
    ) -> HtsResult<Graph> {
        let mut g = Graph::new(ctx, k)?;
        g.builder()?
            .addSequence("ref".into(), Rc::from(reference.as_bytes()), 1, true)?;
        for read in reads {
            g.builder()?
                .addSequence("read".into(), Rc::from(read.as_bytes()), 1, false)?;
        }
        g.builder()?.buildGraphIfNecessary(ctx)?;
        g.generateJunctionTrees(ctx)?;
        Ok(g)
    }
    #[test]
    fn looping_references() -> HtsResult<()> {
        // The eight distinct rows of GATK's loopingReferences data provider.
        for (reference, k, len, unique) in [
            ("GACACACAGTCA", 3, 8, true),
            ("GACACTCACGCACGG", 3, 6, true),
            ("GACATCGACGG", 3, 11, false),
            ("GACATCGACGG", 3, 6, false),
            ("GACATCACATC", 3, 8, true),
            ("ACTGTGGGGGGGGGGGGCCGCG", 5, 14, true),
            ("ACTGTGGGGGGGGGGGGCCGCG", 5, 12, false),
            ("ACTGTTCTCTCTCTCTCCCGCG", 5, 14, true),
        ] {
            let ctx = &mut GraphContext::default();
            let g = build(
                ctx,
                k,
                reference,
                (0..=reference.len() - len).map(|i| reference[i..i + len].to_string()),
            )?;
            let best = JunctionTreeKBestHaplotypeFinder::new(&g)?
                .setJunctionTreeEvidenceWeightThreshold(1)?
                .findBestHaplotypes(ctx, 5)?;
            let bases = best
                .iter()
                .map(|h| h.getBases())
                .collect::<HtsResult<Vec<_>>>()?;
            assert!(
                bases.iter().any(|b| b == reference.as_bytes()),
                "{reference} k={k} read={len}"
            );
            assert_eq!(bases.len() == 1, unique, "{reference} k={k} read={len}");
        }
        Ok(())
    }
    #[test]
    fn phased_haplotypes_keep_linkage() -> HtsResult<()> {
        let ctx = &mut GraphContext::default();
        let r = concat!(
            "AAACAAG",
            "G",
            "TTGGGTTCG",
            "A",
            "GCGGGGTTC",
            "T",
            "CTCGAAGT",
            "T",
            "CTTGGTAATAT",
            "A",
            "GGGGGCCCC"
        );
        let a = concat!(
            "AAACAAG",
            "T",
            "TTGGGTTCG",
            "G",
            "GCGGGGTTC",
            "A",
            "CTCGAAGT",
            "C",
            "CTTGGTAATAT",
            "G",
            "GGGGGCCCC"
        );
        let g = build(
            ctx,
            7,
            r,
            (0..r.len() - 20).flat_map(|i| [a[i..i + 20].to_string(), r[i..i + 20].to_string()]),
        )?;
        assert_eq!(g.getReadThreadingJunctionTrees(false).count(), 10);
        let finder = JunctionTreeKBestHaplotypeFinder::new(&g)?;
        let paths = finder.findBestHaplotypes(ctx, 128)?;
        assert_eq!(paths.len(), 2);
        for expected in [r, a] {
            assert!(paths
                .iter()
                .any(|p| p.getBases().unwrap() == expected.as_bytes()));
        }
        assert_eq!(finder.findBestHaplotypes(ctx, 1)?.len(), 1);
        assert!(finder.findBestHaplotypes(ctx, 0)?.is_empty());
        Ok(())
    }
    #[test]
    fn unsupported_reference_edges_are_not_followed() -> HtsResult<()> {
        let ctx = &mut GraphContext::default();
        let read = concat!("AAAACAC", "TCGA", "CTGTGGGG", "C", "GGGTT").to_string();
        let g = build(
            ctx,
            4,
            "AAAACACCCGAATGTGGGGAGGGTT",
            [read.clone(), read.clone()].into_iter(),
        )?;
        let paths = JunctionTreeKBestHaplotypeFinder::new(&g)?
            .setJunctionTreeEvidenceWeightThreshold(1)?
            .findBestHaplotypes(ctx, 5)?;
        assert_eq!(paths.len(), 1);
        assert_eq!(paths[0].getBases()?, read.as_bytes());
        Ok(())
    }
}

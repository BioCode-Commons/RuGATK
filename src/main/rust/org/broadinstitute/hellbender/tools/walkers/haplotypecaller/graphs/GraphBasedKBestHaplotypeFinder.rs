//! K-best traversal of a sequence graph with GATK score and base tie-breaking.
#![allow(non_snake_case)]
use crate::base_vertex::GraphContext;
use crate::{
    base_utils::BASES_COMPARATOR, failure::HtsResult, k_best_haplotype::KBestHaplotype,
    k_best_haplotype_finder::KBestHaplotypeFinder, seq_graph::SeqGraph, tranche::doubleCompare,
};
use std::cmp::Ordering;

pub struct GraphBasedKBestHaplotypeFinder<'g>(KBestHaplotypeFinder<'g>);
impl<'g> GraphBasedKBestHaplotypeFinder<'g> {
    pub fn new(
        env: &mut GraphContext,
        graph: &'g SeqGraph,
        source: usize,
        sink: usize,
    ) -> HtsResult<Self> {
        Ok(Self(KBestHaplotypeFinder::new(
            env,
            graph,
            vec![source],
            vec![sink],
        )?))
    }
    pub fn fromGraph(env: &mut GraphContext, graph: &'g SeqGraph) -> HtsResult<Self> {
        Ok(Self(KBestHaplotypeFinder::new(
            env,
            graph,
            graph.getSources().collect(),
            graph.getSinks().collect(),
        )?))
    }
    pub fn getGraph(&self) -> &SeqGraph {
        self.0.getGraph()
    }
    pub fn findBestHaplotypes(
        &self,
        env: &mut GraphContext,
        maxNumberOfHaplotypes: i32,
    ) -> HtsResult<Vec<KBestHaplotype<'_>>> {
        let graph = self.getGraph();
        let mut results = vec![];
        let mut queue = PathQueue(vec![]);
        for source in self.0.sources() {
            queue.add(KBestHaplotype::new(source?, graph))?;
        }
        let mut counts = vec![0i32; graph.vertexSet().len()];
        while (results.len() as i32) < maxNumberOfHaplotypes {
            let Some(path) = queue.poll()? else { break };
            let v = path.getLastVertex();
            if self.0.isSink(v) {
                results.push(path);
                continue;
            }
            let count = counts[v];
            counts[v] = count.wrapping_add(1);
            if count < maxNumberOfHaplotypes {
                let edges = graph.outgoingEdgesOf(v);
                let total = edges.iter().fold(0i32, |sum, &e| {
                    sum.wrapping_add(graph.edgeSet()[e].weight.getMultiplicity())
                });
                for &e in edges {
                    queue.add(path.extend(env, e, total)?)?;
                }
            }
        }
        Ok(results)
    }
}
fn compare(a: &KBestHaplotype, b: &KBestHaplotype) -> HtsResult<Ordering> {
    let order = doubleCompare(b.score(), a.score());
    if order != Ordering::Equal {
        return Ok(order);
    }
    Ok(BASES_COMPARATOR(&b.getBases()?, &a.getBases()?).cmp(&0))
}
// Java PriorityQueue does not add an index tie-break. During sift-down
// its left child wins equal keys, unlike Rust's standard BinaryHeap.
struct PathQueue<'g>(Vec<KBestHaplotype<'g>>);
impl<'g> PathQueue<'g> {
    fn add(&mut self, item: KBestHaplotype<'g>) -> HtsResult<()> {
        let mut pos = self.0.len();
        self.0.push(item);
        while pos > 0 {
            let parent = (pos - 1) / 2;
            if !compare(&self.0[pos], &self.0[parent])?.is_lt() {
                break;
            }
            self.0.swap(pos, parent);
            pos = parent;
        }
        Ok(())
    }
    fn poll(&mut self) -> HtsResult<Option<KBestHaplotype<'g>>> {
        if self.0.is_empty() {
            return Ok(None);
        }
        let item = self.0.swap_remove(0);
        let mut pos = 0;
        while pos < self.0.len() / 2 {
            let mut child = pos * 2 + 1;
            if child + 1 < self.0.len() && compare(&self.0[child], &self.0[child + 1])?.is_gt() {
                child += 1;
            }
            if !compare(&self.0[pos], &self.0[child])?.is_gt() {
                break;
            }
            self.0.swap(pos, child);
            pos = child;
        }
        Ok(Some(item))
    }
}

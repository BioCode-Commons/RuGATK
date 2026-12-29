//! Two passes over maximal chains. The second pass uses the error rate
//! inferred from the first. Reference edges survive even a low second score.
#![allow(non_snake_case)]
use crate::{
    base_utils::BASES_COMPARATOR, base_vertex::GraphContext, chain_pruner::ChainPruner,
    failure::HtsResult, kmer::invalid, path::Path,
};
use crate::mutect2_engine_native::{ConstantErrorModel, PileupMath as DigammaCache};
use std::cmp::Ordering;

pub struct AdaptiveChainPruner {
    initialErrorProbability: f64,
    logOddsThreshold: f64,
    seedingLogOddsThreshold: f64,
    maxUnprunedVariants: i32,
}
impl AdaptiveChainPruner {
    pub fn new(
        initialErrorProbability: f64,
        logOddsThreshold: f64,
        seedingLogOddsThreshold: f64,
        maxUnprunedVariants: i32,
    ) -> HtsResult<Self> {
        if initialErrorProbability <= 0.0 || initialErrorProbability.is_nan() {
            return Err(invalid("Must have positive error probability"));
        }
        Ok(Self {
            initialErrorProbability,
            logOddsThreshold,
            seedingLogOddsThreshold,
            maxUnprunedVariants,
        })
    }
    pub fn chainLogOdds(chain: &Path, model: &mut ConstantErrorModel) -> HtsResult<(f64, f64)> {
        let g = chain.getGraph();
        let count = |e: usize| g.edgeSet()[e].weight.getMultiplicity();
        let total = |edges: &[usize]| {
            edges
                .iter()
                .map(|&e| count(e))
                .fold(0i32, i32::wrapping_add)
        };
        let left = chain.getFirstVertex();
        let right = chain.getLastVertex();
        let l = count(chain.getEdges()[0]);
        let r = count(chain.getLastEdge()?);
        let lo = if g.isSource(left) {
            0.0
        } else {
            model.logLikelihoodRatio(total(g.outgoingEdgesOf(left)).wrapping_sub(l), l)?
        };
        let ro = if g.isSink(right) {
            0.0
        } else {
            model.logLikelihoodRatio(total(g.incomingEdgesOf(right)).wrapping_sub(r), r)?
        };
        Ok((lo, ro))
    }
    fn getMaxWeightChain(chains: &[Path]) -> usize {
        // A sequential Java Stream.max keeps the first element in a tie.
        let graph = chains[0].getGraph();
        let weight = |p: &Path| {
            p.getEdges()
                .iter()
                .map(|&e| graph.edgeSet()[e].weight.getMultiplicity())
                .max()
                .unwrap_or(0)
        };
        let mut best = 0;
        let mut bestWeight = weight(&chains[0]);
        for (i, chain) in chains.iter().enumerate().skip(1) {
            let w = weight(chain);
            let a = &chains[best];
            let order = w
                .cmp(&bestWeight)
                .then_with(|| chain.length().cmp(&a.length()))
                .then_with(|| compareStarts(chain, a));
            if order.is_gt() {
                best = i;
                bestWeight = w
            }
        }
        best
    }

    fn likelyErrorChains(
        &self,
        _env: &mut GraphContext,
        chains: &[Path],
        errorRate: f64,
        cache: &mut DigammaCache,
    ) -> HtsResult<Vec<bool>> {
        #[derive(Default)]
        struct Incident {
            seedable: usize,
            outgoing: Vec<(usize, f64)>,
            incoming: Vec<(usize, f64)>,
        }

        // Vertex IDs are equality keys only. Each incident list keeps the
        // chain encounter order of ArrayListMultimap, including duplicates.
        let graph = chains[0].getGraph();
        let mut vertices = std::collections::HashMap::<usize, Incident>::new();
        let mut seeds = Vec::new();
        let mut model = ConstantErrorModel::new(cache, errorRate);
        for (i, chain) in chains.iter().enumerate() {
            let (left, right) = Self::chainLogOdds(chain, &mut model)?;
            let isRef = graph.edgeSet()[chain.getEdges()[0]].weight.isRef();
            let start = chain.getFirstVertex();
            let end = chain.getLastVertex();
            if right >= self.logOddsThreshold || isRef {
                vertices.entry(end).or_default().incoming.push((i, right));
            }
            if left >= self.logOddsThreshold || isRef {
                vertices.entry(start).or_default().outgoing.push((i, left));
            }
            if right >= self.seedingLogOddsThreshold && left >= self.seedingLogOddsThreshold {
                for v in [start, end] {
                    let vertex = vertices.entry(v).or_default();
                    vertex.seedable += 1;
                    if vertex.seedable == 3 {
                        seeds.push(v);
                    }
                }
            }
        }
        self.grow(chains, seeds, |q, v| {
            if let Some(vertex) = vertices.get(&v) {
                for &(i, score) in vertex.outgoing.iter().chain(&vertex.incoming) {
                    q.add(i, score)?;
                }
            }
            Ok(())
        })
    }

    fn grow<'a, 'g>(
        &self,
        chains: &'a [Path<'g>],
        seeds: Vec<usize>,
        mut incident: impl FnMut(&mut ChainQueue<'a, 'g>, usize) -> HtsResult<()>,
    ) -> HtsResult<Vec<bool>> {
        let nVertices = chains[0].getGraph().vertexSet().len();
        let mut queue = ChainQueue { chains, heap: vec![] };
        queue.add(Self::getMaxWeightChain(chains), f64::INFINITY)?;
        let mut processed = vec![false; nVertices];
        let mut enqueue = |q: &mut ChainQueue<'a, 'g>, v: usize| -> HtsResult<()> {
            if !processed[v] {
                incident(q, v)?;
                processed[v] = true;
            }
            Ok(())
        };
        let mut trackTies = seeds.len() > 1
            && (chains.len() as i64) > i64::from(self.maxUnprunedVariants) + 1;
        let mut ambiguous = false;
        for v in seeds {
            enqueue(&mut queue, v)?;
        }
        let mut error = vec![true; chains.len()];
        let mut hasOutgoing = vec![false; nVertices];
        let mut variantCount = 0i32;
        while variantCount <= self.maxUnprunedVariants {
            if trackTies && queue.hasTiedCandidates(&error)? {
                ambiguous = true;
                trackTies = false;
            }
            let Some(i) = queue.poll()? else { break };
            if !error[i] {
                continue;
            }
            // Keep the chain that first exceeds the limit, but do not grow from it.
            error[i] = false;
            let start = chains[i].getFirstVertex();
            if hasOutgoing[start] {
                variantCount = variantCount.wrapping_add(1);
                if variantCount > self.maxUnprunedVariants {
                    if ambiguous {
                        return Err(crate::failure::Failure(
                            69,
                            "Adaptive pruning depends on JVM vertex order at a tied chain limit".into(),
                        ));
                    }
                    continue;
                }
            }
            hasOutgoing[start] = true;
            enqueue(&mut queue, start)?;
            enqueue(&mut queue, chains[i].getLastVertex())?;
        }
        Ok(error)
    }
}
impl ChainPruner for AdaptiveChainPruner {
    fn chainsToRemove<'a, 'g>(
        &self,
        env: &mut GraphContext,
        chains: &'a [Path<'g>],
    ) -> HtsResult<Vec<&'a Path<'g>>> {
        if chains.is_empty() {
            return Ok(vec![]);
        }
        let graph = chains[0].getGraph();
        let mut cache = DigammaCache::default();
        let first =
            self.likelyErrorChains(env, chains, self.initialErrorProbability, &mut cache)?;
        let (mut errorCount, mut totalBases) = (0i32, 0i32);
        for (c, discard) in chains.iter().zip(first) {
            if discard {
                errorCount = errorCount
                    .wrapping_add(graph.edgeSet()[c.getLastEdge()?].weight.getMultiplicity());
            }
            for &e in c.getEdges() {
                totalBases = totalBases.wrapping_add(graph.edgeSet()[e].weight.getMultiplicity());
            }
        }
        let errorRate = errorCount as f64 / totalBases as f64;
        let second = self.likelyErrorChains(env, chains, errorRate, &mut cache)?;
        Ok(chains
            .iter()
            .zip(second)
            .filter_map(|(c, discard)| {
                (discard
                    && !c
                        .getEdges()
                        .iter()
                        .any(|&e| graph.edgeSet()[e].weight.isRef()))
                .then_some(c)
            })
            .collect())
    }
}

// The pinned Guava implementation supplies iteration order for both vertex
// keys and their incident chains. Keys are the exact objects used by JGraphT.
fn compareStarts(x: &Path, y: &Path) -> Ordering {
    let a = x.getGraph().vertexSet()[x.getFirstVertex()].getSequence();
    let b = y.getGraph().vertexSet()[y.getFirstVertex()].getSequence();
    BASES_COMPARATOR(a, b).cmp(&0)
}
/// PriorityQueue with Java's tie rules: equal items do not sift up, and
/// sift-down picks the left child on equal priorities. No implicit ID tie-break.
struct ChainQueue<'a, 'g> {
    chains: &'a [Path<'g>],
    heap: Vec<(usize, f64)>,
}
impl ChainQueue<'_, '_> {
    // Guava's seed-key order can depend on JVM identity hashes. It cannot
    // change the result while the queue has a unique best unprocessed chain,
    // or when the traversal finishes without hitting the variant limit.
    fn hasTiedCandidates(&self, pending: &[bool]) -> HtsResult<bool> {
        let Some(&(first, _)) = self.heap.first() else { return Ok(false) };
        if !pending[first] {
            return Ok(false);
        }
        Ok(self.tiedDescendant(1, pending)? || self.tiedDescendant(2, pending)?)
    }

    fn tiedDescendant(&self, i: usize, pending: &[bool]) -> HtsResult<bool> {
        let Some(&entry) = self.heap.get(i) else { return Ok(false) };
        let head = self.heap[0];
        if self.compare(head, entry)? != Ordering::Equal {
            return Ok(false);
        }
        if entry.0 != head.0 && pending[entry.0] {
            return Ok(true);
        }
        Ok(self.tiedDescendant(2 * i + 1, pending)?
            || self.tiedDescendant(2 * i + 2, pending)?)
    }

    fn compare(&self, a: (usize, f64), b: (usize, f64)) -> HtsResult<Ordering> {
        let order = crate::tranche::doubleCompare(-a.1, -b.1);
        if order != Ordering::Equal || a.0 == b.0 {
            return Ok(order);
        }
        let (x, y) = (&self.chains[a.0], &self.chains[b.0]);
        let order = compareStarts(x, y);
        if order != Ordering::Equal {
            return Ok(order);
        }
        Ok(BASES_COMPARATOR(&x.getBases()?, &y.getBases()?).cmp(&0))
    }
    fn add(&mut self, chain: usize, priority: f64) -> HtsResult<()> {
        let value = (chain, priority);
        let mut pos = self.heap.len();
        self.heap.push(value);
        while pos > 0 {
            let parent = (pos - 1) / 2;
            if !self.compare(value, self.heap[parent])?.is_lt() {
                break;
            }
            self.heap[pos] = self.heap[parent];
            pos = parent;
        }
        self.heap[pos] = value;
        Ok(())
    }
    fn poll(&mut self) -> HtsResult<Option<usize>> {
        let Some(&(first, _)) = self.heap.first() else {
            return Ok(None);
        };
        let last = self.heap.pop().expect("nonempty heap");
        let limit = self.heap.len();
        if limit > 0 {
            let mut pos = 0;
            while pos < limit / 2 {
                let mut child = 2 * pos + 1;
                if child + 1 < limit
                    && self
                        .compare(self.heap[child], self.heap[child + 1])?
                        .is_gt()
                {
                    child += 1;
                }
                if !self.compare(last, self.heap[child])?.is_gt() {
                    break;
                }
                self.heap[pos] = self.heap[child];
                pos = child;
            }
            self.heap[pos] = last;
        }
        Ok(Some(first))
    }
}

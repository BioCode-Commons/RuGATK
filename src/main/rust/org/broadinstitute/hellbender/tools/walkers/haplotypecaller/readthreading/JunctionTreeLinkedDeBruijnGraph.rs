//! Junction-tree assembly for HaplotypeCaller. The ordinary threading
//! graph supplies sample grouping, vertices, adjacency and edge weights.
//! Junction trees retain read segments and refer to edges by stable index.
#![allow(non_snake_case)]

use crate::{
    abstract_read_threading_graph::SequenceForKmers,
    base_graph::{BaseGraph, Edge},
    base_vertex::GraphContext,
    chain_pruner::ChainPruner,
    failure::{Failure, HtsResult},
    junction_tree_k_best_haplotype_finder::DEFAULT_MINIMUM_WEIGHT_FOR_JT_BRANCH_TO_NOT_BE_PRUNED,
    kmer::{bounds, invalid, Kmer},
    multi_de_bruijn_vertex::MultiDeBruijnVertex as Vertex,
    multi_sample_edge::MultiSampleEdge,
    read_threading_graph::ReadThreadingGraph,
    seq_vertex::SeqVertex,
    smith_waterman::{Alignment, OverhangStrategy, Parameters},
};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_map::HashMap as JavaMap,
};
use std::{collections::HashMap, rc::Rc};

fn illegalState(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalStateException: {message}"))
}

pub struct JunctionTreeLinkedDeBruijnGraph {
    assembly: ReadThreadingGraph,
    symbolicEnd: Option<usize>,
    junctions: Junctions,
}

impl JunctionTreeLinkedDeBruijnGraph {
    pub fn new(env: &mut GraphContext, kmerSize: i32) -> HtsResult<Self> {
        Self::withOptions(env, kmerSize, 6, 1)
    }

    pub fn withOptions(
        env: &mut GraphContext,
        kmerSize: i32,
        minBaseQualityToUseInAssembly: i8,
        numPruningSamples: i32,
    ) -> HtsResult<Self> {
        Self::fromAssembly(ReadThreadingGraph::withOptions(
            env, kmerSize, minBaseQualityToUseInAssembly, numPruningSamples,
        )?)
    }

    /// The supplied graph must retain its input sequences for rethreading.
    /// A graph already built by the standard (non-junction) builder has
    /// discarded them and may also have split repeated reference kmers.
    pub fn fromAssembly(assembly: ReadThreadingGraph) -> HtsResult<Self> {
        if assembly.alreadyBuilt && assembly.pending.is_empty() {
            return Err(illegalState("Junction threading requires retained read segments"));
        }
        if assembly.vertexSet().iter().any(|v| v.isEmpty()) {
            return Err(invalid("Empty kmer in assembly"));
        }
        Ok(Self {
            assembly,
            symbolicEnd: None,
            junctions: Junctions::default(),
        })
    }

    pub fn vertexSet(&self) -> &[Vertex] {
        self.assembly.vertexSet()
    }

    pub fn edgeSet(&self) -> &[Edge] {
        self.assembly.edgeSet()
    }

    pub fn getKmerSize(&self) -> i32 {
        self.assembly.kmerSize
    }

    pub fn outgoingEdgesOf(&self, vertex: usize) -> &[usize] {
        self.assembly.outgoingEdgesOf(vertex)
    }

    pub fn incomingEdgesOf(&self, vertex: usize) -> &[usize] {
        self.assembly.incomingEdgesOf(vertex)
    }

    pub fn getEdgeTarget(&self, edge: usize) -> usize {
        self.assembly.getEdgeTarget(edge)
    }

    pub fn getEdgeSource(&self, edge: usize) -> usize {
        self.assembly.getEdgeSource(edge)
    }

    pub fn getReferencePathIndexes(&self, edge: usize) -> &[i32] {
        self.assembly.edgeSet()[edge].weight.getReferencePathIndexes()
    }

    pub fn setThreadingStartOnlyAtExistingVertex(&mut self, value: bool) {
        self.assembly.setThreadingStartOnlyAtExistingVertex(value);
    }

    pub fn addSequence(
        &mut self,
        name: String,
        sequence: Rc<[u8]>,
        count: i32,
        isRef: bool,
    ) -> HtsResult<()> {
        self.assembly.addSequence(name, sequence, count, isRef)
    }

    pub fn addRead(
        &mut self,
        name: &str,
        sample: Option<&str>,
        sequence: Rc<[u8]>,
        qualities: &[u8],
    ) -> HtsResult<()> {
        self.assembly.addRead(name, sample, sequence, qualities)
    }

    pub(crate) fn addReadWithSample<'h>(
        &mut self,
        name: &str,
        sample: impl FnMut() -> HtsResult<Option<&'h str>>,
        sequence: Rc<[u8]>,
        qualities: &[u8],
    ) -> HtsResult<()> {
        self.assembly.addReadWithSample(name, sample, sequence, qualities)
    }

    pub fn findKmer(&self, kmer: &Kmer) -> Option<usize> {
        self.assembly.findKmer(kmer)
    }

    pub fn findStartForJunctionThreading(&self, seq: &SequenceForKmers) -> HtsResult<i32> {
        let k = self.getKmerSize();
        // Like the Java method, exclude the final possible start.
        for i in seq.start..seq.stop - k {
            if self.findKmer(&Kmer::new(seq.sequence.clone(), i, k)?).is_some() {
                return Ok(i);
            }
        }
        Ok(-1)
    }

    pub fn isLowQualityGraph(&self) -> bool {
        false
    }

    fn isThreadingStart(&self, _kmer: &Kmer) -> bool {
        // In 4.7 the separate kmers set queried here is never populated.
        // trackKmer writes only to kmerToVertexMap.
        !self.assembly.startThreadingOnlyAtExistingVertex
    }

    fn findStart(&self, seq: &SequenceForKmers) -> HtsResult<i32> {
        if seq.isRef {
            return Ok(0);
        }
        let k = self.getKmerSize();
        if seq.start >= seq.stop - k {
            return Ok(-1);
        }
        let first = Kmer::new(seq.sequence.clone(), seq.start, k)?;
        if self.isThreadingStart(&first) {
            return Ok(seq.start);
        }
        // The empty start set rules out every later kmer too. Keep the
        // first invalid-window exception when stop extends beyond input.
        let invalidStart = seq.sequence.len() as i32 - k + 1;
        if invalidStart < seq.stop - k {
            Kmer::new(seq.sequence.clone(), invalidStart, k)?;
        }
        Ok(-1)
    }

    fn trackKmer(&mut self, kmer: Kmer, id: usize) {
        self.assembly.kmerToVertexMap.entry(kmer).or_insert(id);
    }

    fn getNextKmerVertexForChainExtension(&self, kmer: &Kmer) -> Option<usize> {
        // Repeated kmers, even the reference source, share one vertex.
        self.findKmer(kmer)
    }

    fn getOrCreateKmerVertex(&mut self, env: &mut GraphContext, mut kmer: Kmer) -> HtsResult<usize> {
        if let Some(v) = self.getNextKmerVertexForChainExtension(&kmer) {
            return Ok(v);
        }
        let v = Vertex::newIn(env, &self.assembly.graph.objects, kmer.bases(), false)?;
        let id = self.assembly.graph.addVertex(env, v)?;
        self.trackKmer(kmer, id);
        Ok(id)
    }

    pub fn buildGraphIfNecessary(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        if self.assembly.alreadyBuilt {
            return Ok(());
        }
        // preprocessReads is a no-op and shouldRemoveReadsAfterGraphConstruction
        // is false. Keep every segment in its original sample group and order.
        let pending = std::mem::take(&mut self.assembly.pending);
        for (_, sample) in &pending {
            for seq in sample {
                if let Err(e) = self.threadSequence(env, seq) {
                    self.assembly.pending = pending;
                    return Err(e);
                }
            }
            for edge in &mut self.assembly.graph.edges {
                edge.weight.flushSingleSampleMultiplicity();
            }
        }
        self.assembly.pending = pending;
        self.assembly.alreadyBuilt = true;
        for &id in self.assembly.kmerToVertexMap.values() {
            let v = &mut self.assembly.graph.vertices[id];
            let info = format!("{}+", v.getAdditionalInfo());
            v.setAdditionalInfo(info);
        }
        Ok(())
    }

    fn threadSequence(&mut self, env: &mut GraphContext, seq: &SequenceForKmers) -> HtsResult<()> {
        let start = self.findStart(seq)?;
        if start < 0 {
            return Ok(());
        }
        let k = self.getKmerSize();
        let mut vertex = self.getOrCreateKmerVertex(env, Kmer::new(seq.sequence.clone(), start, k)?)?;
        self.increaseCountsInMatchedKmers(seq, vertex)?;
        if seq.isRef {
            if let Some(previous) = &self.assembly.refSource {
                return Err(illegalState(format!(
                    "Found two refSources! prev: {previous}, new: {}", self.assembly.vertexSet()[vertex],
                )));
            }
            self.assembly.referencePath = Some(vec![vertex]);
            self.assembly.refSource = Some(Kmer::new(seq.sequence.clone(), seq.start, k)?);
        }
        for i in start + 1..=seq.stop - k {
            vertex = self.extendChainByOne(env, vertex, seq, i)?;
            if seq.isRef {
                self.assembly.referencePath.as_mut().expect("reference started").push(vertex);
            }
        }
        Ok(())
    }

    fn increaseCountsInMatchedKmers(
        &mut self,
        seq: &SequenceForKmers,
        original: usize,
    ) -> HtsResult<()> {
        let mut v = original;
        for offset in (0..self.getKmerSize() - 1).rev() {
            let &[edge] = self.incomingEdgesOf(v) else { break };
            let prior = self.getEdgeSource(edge);
            if self.assembly.vertexSet()[prior].getSuffix()? != self.vertexSet()[original].getSequence()[offset as usize] {
                break;
            }
            self.assembly.graph.edges[edge].weight.incMultiplicity(seq.count)?;
            v = prior;
        }
        Ok(())
    }

    fn extendChainByOne(
        &mut self,
        env: &mut GraphContext,
        prev: usize,
        seq: &SequenceForKmers,
        i: i32,
    ) -> HtsResult<usize> {
        if let Some(edge) = self.matchingEdge(prev, &seq.sequence, i)? {
            self.assembly.graph.edges[edge].weight.incMultiplicity(seq.count)?;
            return Ok(self.getEdgeTarget(edge));
        }
        let kmer = Kmer::new(seq.sequence.clone(), i, self.getKmerSize())?;
        let target = self.getOrCreateKmerVertex(env, kmer)?;
        let weight = MultiSampleEdge::new(seq.isRef, seq.count, self.assembly.numPruningSamples)?;
        self.assembly.graph.addEdge(env, prev, target, weight)?;
        Ok(target)
    }

    fn matchingEdge(&self, vertex: usize, sequence: &[u8], i: i32) -> HtsResult<Option<usize>> {
        let pos = i + self.getKmerSize() - 1;
        for &edge in self.outgoingEdgesOf(vertex) {
            let target = self.getEdgeTarget(edge);
            if self.assembly.vertexSet()[target].getSuffix()? ==
                *sequence.get(pos as usize).ok_or_else(|| bounds(pos, sequence.len()))?
            {
                return Ok(Some(edge));
            }
        }
        Ok(None)
    }

    pub fn pruneLowWeightChains(
        &mut self,
        env: &mut GraphContext,
        pruner: &dyn ChainPruner,
    ) -> HtsResult<()> {
        self.beforeTopologyChange()?;
        pruner.pruneLowWeightChains(env, &mut self.assembly)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn recoverDanglingTails(
        &mut self,
        env: &mut GraphContext,
        pruneFactor: i32,
        minDanglingBranchLength: i32,
        recoverAll: bool,
        minMatchingBases: i32,
        mut aligner: impl FnMut(
            &[u8],
            &[u8],
            Parameters,
            OverhangStrategy,
        ) -> Result<Alignment, &'static str>,
        parameters: Parameters,
    ) -> HtsResult<()> {
        self.beforeTopologyChange()?;
        self.assembly.recoverDanglingTailsWithReferencePath(
            env, pruneFactor, minDanglingBranchLength, recoverAll, minMatchingBases,
            |_, r, a, p, s| aligner(r, a, p, s).map_err(invalid),
            parameters, Self::getReferencePath,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn recoverDanglingHeads(
        &mut self,
        env: &mut GraphContext,
        pruneFactor: i32,
        minDanglingBranchLength: i32,
        recoverAll: bool,
        minMatchingBases: i32,
        mut aligner: impl FnMut(
            &[u8],
            &[u8],
            Parameters,
            OverhangStrategy,
        ) -> Result<Alignment, &'static str>,
        parameters: Parameters,
    ) -> HtsResult<()> {
        self.beforeTopologyChange()?;
        self.assembly.recoverDanglingHeadsWithReferencePath(
            env, pruneFactor, minDanglingBranchLength, recoverAll, minMatchingBases,
            |_, r, a, p, s| aligner(r, a, p, s).map_err(invalid),
            parameters, Self::getReferencePath,
        )
    }

    fn beforeTopologyChange(&self) -> HtsResult<()> {
        if self.symbolicEnd.is_some() {
            return Err(illegalState("Cannot renumber edges after junction threading"));
        }
        Ok(())
    }

    pub fn hasCycles(&self, env: &mut GraphContext) -> HtsResult<bool> {
        self.assembly.hasCycles(env)
    }

    pub fn referencePath(&self) -> Option<&[usize]> {
        self.assembly.referencePath()
    }

    // The finder takes integer handles and validates them against the
    // vertex set. A missing reference never aliases a real vertex.
    pub fn getReferenceSourceVertex(&self) -> usize {
        self.referencePath().and_then(|p| p.first()).copied().unwrap_or(usize::MAX)
    }

    pub fn getReferenceSinkVertex(&self) -> usize {
        self.referencePath().and_then(|p| p.last()).copied().unwrap_or(usize::MAX)
    }

    pub fn getReferencePathForwardFromKmer(
        &self,
        targetKmer: usize,
        blacklistedEdge: Option<usize>,
    ) -> Vec<usize> {
        Self::getReferencePath(&self.assembly, targetKmer, false, blacklistedEdge)
    }

    pub fn getReferencePathBackwardsForKmer(&self, targetKmer: usize) -> Vec<usize> {
        Self::getReferencePath(&self.assembly, targetKmer, true, None)
    }

    fn getReferencePath(
        graph: &ReadThreadingGraph,
        targetKmer: usize,
        upwards: bool,
        blacklistedEdge: Option<usize>,
    ) -> Vec<usize> {
        let reference = graph.referencePath().unwrap_or_default();
        // A repeated reference vertex is anchored at its first occurrence
        // for a dangling head and at its last occurrence for a tail.
        if upwards {
            return match reference.iter().position(|&v| v == targetKmer) {
                Some(i) => reference[..=i].iter().rev().copied().collect(),
                None => vec![targetKmer],
            };
        }
        let mut extra = Vec::new();
        let mut vertex = targetKmer;
        loop {
            if let Some(index) = reference.iter().rposition(|&v| v == vertex) {
                extra.extend_from_slice(&reference[index..]);
                break;
            }
            extra.push(vertex);
            let mut allowed = graph.outgoingEdgesOf(vertex).iter().copied()
                .filter(|&e| Some(e) != blacklistedEdge);
            let Some(edge) = allowed.next() else { break };
            if allowed.next().is_some() {
                break;
            }
            vertex = graph.getEdgeTarget(edge);
            if extra.contains(&vertex) {
                eprintln!("Dangling End recovery killed because of a loop (getReferencePathForwardFromKmer)");
                break;
            }
        }
        extra
    }

    pub fn toSequenceGraph(&self) -> HtsResult<BaseGraph<SeqVertex>> {
        Err(Failure(3, "java.lang.UnsupportedOperationException: Cannot construct a sequence graph using JunctionTreeLinkedDeBruijnGraph".into()))
    }

    pub fn getReferenceBytes(
        &self,
        fromVertex: usize,
        toVertex: usize,
        includeStart: bool,
        includeStop: bool,
    ) -> HtsResult<Option<Vec<u8>>> {
        let vertices = self.assembly.vertexSet();
        let first = vertices.get(fromVertex)
            .ok_or_else(|| invalid("Starting vertex in requested path cannot be null."))?;
        let last = vertices.get(toVertex)
            .ok_or_else(|| invalid("From vertex in requested path cannot be null."))?;
        let path = self.referencePath().ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let from = path.iter().position(|&v| v == fromVertex).map_or(0, |i| i + 1);
        let to = path.iter().rposition(|&v| v == toVertex).unwrap_or(0);
        let mut bases = Vec::new();
        if includeStart {
            bases.extend_from_slice(first.getAdditionalSequence(true)?);
        }
        for &v in path.get(from..to).unwrap_or_default() {
            bases.extend_from_slice(vertices[v].getAdditionalSequence(self.assembly.isSource(v))?);
        }
        if includeStop {
            bases.extend_from_slice(last.getAdditionalSequence(self.assembly.isSource(toVertex))?);
        }
        Ok((!bases.is_empty()).then_some(bases))
    }

    fn reachable(&self, start: usize, forward: bool) -> Vec<bool> {
        let mut seen = vec![false; self.vertexSet().len()];
        let mut pending = vec![start];
        seen[start] = true;
        while let Some(v) = pending.pop() {
            let links = if forward { self.outgoingEdgesOf(v) } else { self.incomingEdgesOf(v) };
            for &e in links {
                let next = if forward { self.getEdgeTarget(e) } else { self.getEdgeSource(e) };
                if !seen[next] {
                    seen[next] = true;
                    pending.push(next);
                }
            }
        }
        seen
    }

    pub fn removePathsNotConnectedToRef(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        self.beforeTopologyChange()?;
        let start = self.getReferenceSourceVertex();
        let stop = self.getReferenceSinkVertex();
        if start == usize::MAX || stop == usize::MAX {
            return Err(illegalState("Graph must have ref source and sink vertices"));
        }
        if self.vertexSet().len() > 1 {
            // The reference path can revisit either endpoint. The standard
            // graph's incident-edge test cannot identify these endpoints.
            let fromSource = self.reachable(start, true);
            let toSink = self.reachable(stop, false);
            let remove: Vec<_> = self.assembly.edgeSet().iter()
                .map(|e| !fromSource[e.source] || !toSink[e.target]).collect();
            self.assembly.removeChainsAndOrphans(env, &remove)?;
        }
        self.checkUniqueEnd(self.assembly.getSinks(), "sink")?;
        self.checkUniqueEnd(self.assembly.getSources(), "source")
    }

    fn checkUniqueEnd(&self, mut nodes: impl Iterator<Item = usize>, kind: &str) -> HtsResult<()> {
        if let (Some(a), Some(b)) = (nodes.next(), nodes.next()) {
            let ids = [a, b].into_iter().chain(nodes)
                .map(|v| self.assembly.vertexSet()[v].to_string()).collect::<Vec<_>>();
            return Err(illegalState(format!(
                "Should have eliminated all but the reference {kind}, but found [{}]", ids.join(", ")
            )));
        }
        Ok(())
    }

    pub fn postProcessForHaplotypeFinding(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        self.postProcessWithEdgeHashes(env, None)
    }

    /// MultiSampleEdge inherits Object.hashCode. When a junction has
    /// multiple children their order can decide a tied K-best traversal.
    /// Optional JVM hash inputs follow the graph's edgeSet, including
    /// the final symbolic edge. Without them, defer the order check until
    /// pruning and already-accounted paths have removed irrelevant branches.
    pub fn postProcessWithEdgeHashes(
        &mut self,
        env: &mut GraphContext,
        edgeHashes: Option<&[i32]>,
    ) -> HtsResult<()> {
        self.annotateEdgesWithReferenceIndices()?;
        self.generateWithEdgeHashes(env, edgeHashes)?;
        self.pruneJunctionTrees(DEFAULT_MINIMUM_WEIGHT_FOR_JT_BRANCH_TO_NOT_BE_PRUNED);
        Ok(())
    }

    fn annotateEdgesWithReferenceIndices(&mut self) -> HtsResult<()> {
        let path = self.assembly.referencePath.as_deref()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let graph = &mut self.assembly.graph;
        for (i, pair) in path.windows(2).enumerate() {
            let edge = graph.outgoingEdgesOf(pair[0]).iter().copied()
                .find(|&e| graph.getEdgeTarget(e) == pair[1])
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            graph.edges[edge].weight.addReferenceIndex(i as i32);
        }
        Ok(())
    }

    pub fn generateJunctionTrees(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        self.generateWithEdgeHashes(env, None)
    }

    pub fn generateWithEdgeHashes(
        &mut self,
        env: &mut GraphContext,
        edgeHashes: Option<&[i32]>,
    ) -> HtsResult<()> {
        if !self.assembly.alreadyBuilt {
            return Err(illegalState("Assembly graph has not been constructed, please call BuildGraphIfNecessary() before trying to thread reads to the graph"));
        }
        let symbolicEnd = if let Some(id) = self.symbolicEnd {
            id
        } else {
            let sink = self.getReferenceSinkVertex();
            if sink == usize::MAX {
                return Err(Failure(3, "java.lang.NullPointerException".into()));
            }
            let end = Vertex::newIn(env, &self.assembly.graph.objects, Rc::from(&b"_"[..]), false)?;
            let v = self.assembly.graph.addVertex(env, end)?;
            let id = self.assembly.edgeSet().len();
            let weight = MultiSampleEdge::new(false, 1, self.assembly.numPruningSamples)?;
            self.assembly.graph.addEdge(env, sink, v, weight)?;
            self.symbolicEnd = Some(id);
            id
        };
        let mut helper = JunctionTreeThreadingHelper {
            trackedNodes: Vec::with_capacity(3),
            symbolicEnd,
            junctions: Junctions::default(),
            order: ChildOrder { hashes: edgeHashes, branches: HashMap::new() },
        };
        for (_, seqs) in &self.assembly.pending {
            for seq in seqs {
                self.threadSequenceForJunctionTree(seq, &mut helper)?;
            }
        }
        let JunctionTreeThreadingHelper { mut junctions, order, .. } = helper;
        order.writeChildren(&mut junctions)?;
        self.junctions = junctions;
        Ok(())
    }

    fn extendJunctionThreadingByOne(
        &self,
        prev: usize,
        sequence: &[u8],
        start: i32,
        alterTrees: Option<&mut JunctionTreeThreadingHelper<'_>>,
    ) -> HtsResult<Option<usize>> {
        let Some(edge) = self.matchingEdge(prev, sequence, start)? else {
            return Ok(None);
        };
        if let Some(helper) = alterTrees {
            helper.addTreeIfNecessary(self, prev);
            if self.outgoingEdgesOf(prev).len() != 1 {
                helper.addEdgeToJunctionTreeNodes(edge)?;
            }
        }
        Ok(Some(self.getEdgeTarget(edge)))
    }

    fn threadSequenceForJunctionTree(
        &self,
        seq: &SequenceForKmers,
        helper: &mut JunctionTreeThreadingHelper<'_>,
    ) -> HtsResult<()> {
        if seq.isRef {
            return Ok(());
        }
        helper.clear();
        let start = self.findStartForJunctionThreading(seq)?;
        if start == -1 {
            return Ok(());
        }
        let k = self.getKmerSize();
        let mut last = self.findKmer(&Kmer::new(seq.sequence.clone(), start, k)?)
            .expect("matched the starting kmer");
        let mut rediscover = false;
        for i in start + 1..=seq.stop - k {
            let mut vertex = if rediscover {
                self.findKmer(&Kmer::new(seq.sequence.clone(), i, k)?)
            } else {
                self.extendJunctionThreadingByOne(last, &seq.sequence, i, Some(helper))?
            };
            if vertex.is_none() && !rediscover {
                // A missing base may be corrected only on an unambiguous
                // edge. The lookahead is read-only; the real traversal
                // resumes one base farther on, without counting it twice.
                if let &[edge] = self.outgoingEdgesOf(last) {
                    let next = self.getEdgeTarget(edge);
                    let mut tentative = Some(next);
                    for j in i + 1..=(seq.stop - k).min(i + k) {
                        let Some(current) = tentative else { break };
                        tentative = self.extendJunctionThreadingByOne(
                            current, &seq.sequence, j, None,
                        )?;
                    }
                    if tentative.is_some() {
                        vertex = Some(next);
                    }
                }
            }
            if let Some(v) = vertex {
                last = v;
                rediscover = false;
            } else {
                helper.clear();
                rediscover = true;
            }
        }
        if last == self.getReferenceSinkVertex() {
            helper.addEdgeToJunctionTreeNodes(helper.symbolicEnd)?;
        }
        Ok(())
    }

    pub fn getJunctionTreeForNode(&self, vertex: usize) -> Option<&ThreadingTree> {
        self.junctions.trees.get(&vertex)
    }

    pub fn node(&self, index: usize) -> &ThreadingNode {
        &self.junctions.nodes[index]
    }

    /// The caller has already emitted the paths in accounted. Child order
    /// cannot affect the priority queue if at most one further path enters it.
    pub(crate) fn childrenForDecision(
        &self,
        node: usize,
        outgoingEdges: &[usize],
        accounted: &std::collections::HashSet<usize>,
    ) -> HtsResult<&[(usize, usize)]> {
        let parent = self.node(node);
        if parent.unordered && parent.childrenNodes.len() > 1 {
            let mut eligible = parent.childrenNodes.iter().filter(|&&(edge, child)| {
                !accounted.contains(&edge) && !self.node(child).isSymbolicEnd()
            });
            if eligible.nth(1).is_some()
                && parent.childrenNodes.iter().all(|(edge, _)| outgoingEdges.contains(edge))
            {
                return Err(unsupportedOrder());
            }
            // Inconsistent children cause the finder's original GATKException
            // before any local candidate list reaches its priority queue.
        }
        Ok(parent.childEntries())
    }

    pub fn pruneJunctionTrees(&mut self, minimumEdgeWeight: i32) {
        let Junctions { trees, nodes } = &mut self.junctions;
        // Nodes are allocated after their parents. Reverse iteration
        // preserves recursive pruning without a call stack per branch.
        for i in (0..nodes.len()).rev() {
            let (earlier, later) = nodes.split_at_mut(i + 1);
            earlier[i].childrenNodes.retain(|&(_, child)| {
                later[child - (i + 1)].getEvidenceCount() >= minimumEdgeWeight
            });
        }
        trees.retain(|_, tree| tree.isEmptyTree(nodes));
    }
}

#[derive(Default)]
struct Junctions {
    trees: HashMap<usize, ThreadingTree>,
    nodes: Vec<ThreadingNode>,
}

pub struct ThreadingTree {
    rootNode: usize,
}

impl ThreadingTree {
    fn getAndIncrementRootNode(&self, nodes: &mut [ThreadingNode]) -> usize {
        nodes[self.rootNode].incrementCount();
        self.rootNode
    }

    fn isEmptyTree(&self, nodes: &[ThreadingNode]) -> bool {
        // Despite the Java name this is a keep predicate.
        !nodes[self.rootNode].hasNoEvidence()
    }

    pub fn getRootNode(&self) -> usize {
        self.rootNode
    }
}

#[derive(Default)]
pub struct ThreadingNode {
    childrenNodes: Vec<(usize, usize)>,
    count: i32,
    symbolicEnd: bool,
    unordered: bool,
}

impl ThreadingNode {
    fn incrementCount(&mut self) {
        self.count = self.count.wrapping_add(1);
    }

    pub fn getChildrenNodes(&self) -> HtsResult<&[(usize, usize)]> {
        if self.unordered && self.childrenNodes.len() > 1 {
            return Err(unsupportedOrder());
        }
        Ok(self.childEntries())
    }

    /// Suitable for commutative count sums and existence checks only.
    pub(crate) fn childEntries(&self) -> &[(usize, usize)] {
        &self.childrenNodes
    }

    pub fn getNode(&self, edge: usize) -> Option<usize> {
        self.childrenNodes.iter().find(|&&(e, _)| e == edge).map(|&(_, child)| child)
    }

    pub fn hasNoEvidence(&self) -> bool {
        self.childrenNodes.is_empty()
    }

    pub fn getEvidenceCount(&self) -> i32 {
        self.count
    }

    pub fn isSymbolicEnd(&self) -> bool {
        self.symbolicEnd
    }
}

struct JunctionTreeThreadingHelper<'a> {
    trackedNodes: Vec<usize>,
    symbolicEnd: usize,
    junctions: Junctions,
    order: ChildOrder<'a>,
}

impl JunctionTreeThreadingHelper<'_> {
    fn vertexWarrantsJunctionTree(graph: &JunctionTreeLinkedDeBruijnGraph, vertex: usize) -> bool {
        graph.outgoingEdgesOf(vertex).iter()
            .any(|&e| graph.incomingEdgesOf(graph.getEdgeTarget(e)).len() > 1)
    }

    fn addTreeIfNecessary(&mut self, graph: &JunctionTreeLinkedDeBruijnGraph, prev: usize) {
        if !Self::vertexWarrantsJunctionTree(graph, prev) {
            return;
        }
        let Junctions { trees, nodes } = &mut self.junctions;
        let tree = trees.entry(prev).or_insert_with(|| {
            let rootNode = nodes.len();
            nodes.push(ThreadingNode::default());
            ThreadingTree { rootNode }
        });
        // A read revisiting a vertex can track the same node repeatedly.
        self.trackedNodes.push(tree.getAndIncrementRootNode(nodes));
    }

    fn addEdgeToJunctionTreeNodes(&mut self, edge: usize) -> HtsResult<()> {
        let nodes = &mut self.junctions.nodes;
        for cursor in &mut self.trackedNodes {
            let next = self.order.addEdge(nodes, *cursor, edge)?;
            if next == nodes.len() {
                nodes.push(ThreadingNode {
                    symbolicEnd: edge == self.symbolicEnd,
                    ..ThreadingNode::default()
                });
            }
            nodes[next].incrementCount();
            *cursor = next;
        }
        Ok(())
    }

    fn clear(&mut self) {
        self.trackedNodes.clear();
    }
}

/// An edge is an object, not a pair of vertices. Distinct edge objects
/// can share the same identity hash without being equal.
struct EdgeKey {
    id: usize,
    identityHash: i32,
}

impl JavaHash for EdgeKey {
    fn java_hash(&self) -> i32 {
        self.identityHash
    }
}

impl JavaEq for EdgeKey {
    fn java_equals(&self, other: &Self) -> bool {
        self.id == other.id
    }
}

struct ChildOrder<'a> {
    hashes: Option<&'a [i32]>,
    branches: HashMap<usize, JavaMap<EdgeKey, usize>>,
}

fn unsupportedOrder() -> Failure {
    Failure(69, "Junction tree traversal needs the original MultiSampleEdge identity hashes for branching nodes".into())
}

impl ChildOrder<'_> {
    fn addEdge(&mut self, nodes: &mut [ThreadingNode], parent: usize, edge: usize) -> HtsResult<usize> {
        let next = nodes.len();
        if self.hashes.is_none() {
            let current = &mut nodes[parent];
            if let Some(existing) = current.getNode(edge) {
                return Ok(existing);
            }
            current.unordered = !current.childrenNodes.is_empty();
            current.childrenNodes.push((edge, next));
            return Ok(next);
        }
        let first = &mut nodes[parent].childrenNodes;
        let Some(&(oldEdge, oldChild)) = first.first() else {
            first.push((edge, next));
            return Ok(next);
        };
        // A one-entry HashMap(2) never resizes on a repeated lookup. At
        // the second edge replay the first insertion, then keep every
        // computeIfAbsent call, including hits that can trigger a resize.
        let hashes = self.hashes;
        let key = |id: usize| -> HtsResult<EdgeKey> {
            let identityHash = *hashes.and_then(|h| h.get(id)).ok_or_else(unsupportedOrder)?;
            Ok(EdgeKey { id, identityHash })
        };
        let children = match self.branches.entry(parent) {
            std::collections::hash_map::Entry::Occupied(slot) => slot.into_mut(),
            std::collections::hash_map::Entry::Vacant(slot) => {
                if oldEdge == edge {
                    return Ok(oldChild);
                }
                let mut map = JavaMap::withCapacity(2).map_err(|_| invalid("Invalid initial capacity"))?;
                let _ = map.computeIfAbsent(key(oldEdge)?, |_| Some(oldChild))
                    .map_err(|_| unsupportedOrder())?;
                slot.insert(map)
            }
        };
        // An unsupported JDK tree bin must not fall back to insertion order.
        children.computeIfAbsent(key(edge)?, |_| Some(next))
            .map_err(|_| unsupportedOrder())?
            .map(|value| *value)
            .ok_or_else(unsupportedOrder)
    }

    fn writeChildren(self, junctions: &mut Junctions) -> HtsResult<()> {
        for (parent, ordered) in self.branches {
            let children = &mut junctions.nodes[parent].childrenNodes;
            children.clear();
            for (edge, &child) in ordered.entrySet().map_err(|_| unsupportedOrder())? {
                children.push((edge.id, child));
            }
        }
        Ok(())
    }
}

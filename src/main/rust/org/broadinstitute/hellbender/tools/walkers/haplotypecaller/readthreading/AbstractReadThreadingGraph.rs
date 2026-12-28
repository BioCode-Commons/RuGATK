//! Sequence intake and construction shared by GATK read-threading graphs.
//! Dangling-end alignment and merging share a caller-supplied reference path.
#![allow(non_snake_case)]
use crate::base_vertex::GraphContext;
use crate::{
    failure::{Failure, HtsResult},
    kmer::{bounds, invalid, Kmer},
    multi_de_bruijn_vertex::MultiDeBruijnVertex as Vertex,
    multi_sample_edge::MultiSampleEdge,
    read_threading_graph::ReadThreadingGraph,
};
use std::rc::Rc;
pub struct SequenceForKmers {
    pub name: String,
    pub sequence: Rc<[u8]>,
    pub start: i32,
    pub stop: i32,
    pub count: i32,
    pub isRef: bool,
}
impl SequenceForKmers {
    pub fn new(
        name: String,
        sequence: Rc<[u8]>,
        start: i32,
        stop: i32,
        count: i32,
        isRef: bool,
    ) -> HtsResult<Self> {
        if start < 0 {
            return Err(invalid(format!("Invalid start {start}")));
        }
        if stop < start {
            return Err(invalid(format!("Invalid stop {stop}")));
        }
        if count <= 0 {
            return Err(invalid(format!("Invalid count {count}")));
        }
        Ok(Self {
            name,
            sequence,
            start,
            stop,
            count,
            isRef,
        })
    }
}
impl ReadThreadingGraph {
    pub fn setThreadingStartOnlyAtExistingVertex(&mut self, value: bool) {
        self.startThreadingOnlyAtExistingVertex = value
    }
    pub fn findKmer(&self, kmer: &Kmer) -> Option<usize> {
        self.kmerToVertexMap.get(kmer).copied()
    }
    pub fn referencePath(&self) -> Option<&[usize]> {
        self.referencePath.as_deref()
    }
    pub fn findStart(&self, seq: &SequenceForKmers) -> HtsResult<i32> {
        if seq.isRef {
            return Ok(0);
        }
        for i in seq.start..seq.stop - self.kmerSize {
            let k = Kmer::new(seq.sequence.clone(), i, self.kmerSize)?;
            if self.isThreadingStart(&k, self.startThreadingOnlyAtExistingVertex) {
                return Ok(i);
            }
        }
        Ok(-1)
    }
    pub fn addSequence(
        &mut self,
        seqName: String,
        sequence: Rc<[u8]>,
        count: i32,
        isRef: bool,
    ) -> HtsResult<()> {
        let stop = sequence.len() as i32;
        self.addSegment(
            Some("XXX_UNNAMED_XXX"),
            SequenceForKmers::new(seqName, sequence, 0, stop, count, isRef)?,
        )
    }
    fn addSegment(&mut self, sample: Option<&str>, seq: SequenceForKmers) -> HtsResult<()> {
        if self.alreadyBuilt {
            return Err(Failure(3,"java.lang.IllegalStateException: Attempting to add sequence to a graph that has already been built".into()));
        }
        // The pending map in GATK is a LinkedHashMap, including the anonymous reference sample.
        if let Some((_, reads)) = self
            .pending
            .iter_mut()
            .find(|(s, _)| s.as_deref() == sample)
        {
            reads.push(seq);
        } else {
            self.pending.push((sample.map(str::to_owned), vec![seq]));
        }
        Ok(())
    }
    pub fn addRead(
        &mut self,
        name: &str,
        sample: Option<&str>,
        sequence: Rc<[u8]>,
        qualities: &[u8],
    ) -> HtsResult<()> {
        self.addReadWithSample(name, || Ok(sample), sequence, qualities)
    }
    pub(crate) fn addReadWithSample<'h>(
        &mut self,
        name: &str,
        mut sample: impl FnMut() -> HtsResult<Option<&'h str>>,
        sequence: Rc<[u8]>,
        qualities: &[u8],
    ) -> HtsResult<()> {
        let mut lastGood = -1;
        for end in 0..=sequence.len() {
            if end == sequence.len()
                || !self.baseIsUsableForAssembly(
                    sequence[end],
                    *qualities
                        .get(end)
                        .ok_or_else(|| bounds(end as i32, qualities.len()))?
                        as i8,
                )
            {
                let start = lastGood;
                let end = end as i32;
                if start != -1 && end - start >= self.kmerSize {
                    let segment = SequenceForKmers::new(
                        format!("{name}_{start}_{end}"),
                        sequence.clone(),
                        start,
                        end,
                        1,
                        false,
                    )?;
                    self.addSegment(sample()?, segment)?;
                }
                lastGood = -1;
            } else if lastGood == -1 {
                lastGood = end as i32;
            }
        }
        Ok(())
    }
    fn baseIsUsableForAssembly(&self, base: u8, qual: i8) -> bool {
        base != b'N' && qual >= self.minBaseQualityToUseInAssembly
    }
    pub fn buildGraphIfNecessary(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        if self.alreadyBuilt {
            return Ok(());
        }
        self.preprocessReads()?;
        let pending = std::mem::take(&mut self.pending);
        for (_, seqs) in &pending {
            for seq in seqs {
                if let Err(e) = self.threadSequence(env, seq) {
                    self.pending = pending;
                    return Err(e);
                }
            }
            for e in &mut self.graph.edges {
                e.weight.flushSingleSampleMultiplicity()
            }
        }
        self.alreadyBuilt = true;
        // Each mapped vertex is updated independently. No graph traversal observes this loop's order.
        for &v in self.kmerToVertexMap.values() {
            let vertex = &mut self.graph.vertices[v];
            let info = format!("{}+", vertex.getAdditionalInfo());
            vertex.setAdditionalInfo(info);
        }
        Ok(())
    }
    fn threadSequence(&mut self, env: &mut GraphContext, seq: &SequenceForKmers) -> HtsResult<()> {
        let start = self.findStart(seq)?;
        if start < 0 {
            return Ok(());
        }
        let mut v = self.getOrCreateKmerVertex(env, &seq.sequence, start)?;
        self.increaseCountsInMatchedKmers(seq, v, v, self.kmerSize - 2)?;
        if seq.isRef {
            if let Some(prev) = &self.refSource {
                return Err(Failure(3,format!("java.lang.IllegalStateException: Found two refSources! prev: {prev}, new: {}",self.vertices[v])));
            }
            self.referencePath = Some(vec![v]);
            self.refSource = Some(Kmer::new(seq.sequence.clone(), seq.start, self.kmerSize)?);
        }
        for i in start + 1..=seq.stop - self.kmerSize {
            v = self.extendChainByOne(env, v, &seq.sequence, i, seq.count, seq.isRef)?;
            if seq.isRef {
                self.referencePath
                    .as_mut()
                    .expect("reference started")
                    .push(v)
            }
        }
        Ok(())
    }
    fn increaseCountsInMatchedKmers(
        &mut self,
        seq: &SequenceForKmers,
        mut vertex: usize,
        original: usize,
        mut offset: i32,
    ) -> HtsResult<()> {
        // In the production traversal increaseCountsThroughBranches is false.
        while offset >= 0 {
            let &[edge] = self.incomingEdgesOf(vertex) else {
                break;
            };
            let prev = self.getEdgeSource(edge);
            if self.vertices[prev].getSuffix()?
                != self.vertices[original].getSequence()[offset as usize]
            {
                break;
            }
            self.graph.edges[edge].weight.incMultiplicity(seq.count)?;
            vertex = prev;
            offset -= 1;
        }
        Ok(())
    }
    fn getOrCreateKmerVertex(
        &mut self,
        env: &mut GraphContext,
        sequence: &Rc<[u8]>,
        start: i32,
    ) -> HtsResult<usize> {
        let k = Kmer::new(sequence.clone(), start, self.kmerSize)?;
        if let Some(v) = self.getKmerVertex(&k, true) {
            return Ok(v);
        }
        self.createVertex(env, k)
    }
    pub(crate) fn getKmerVertex(&self, k: &Kmer, allowRefSource: bool) -> Option<usize> {
        if !allowRefSource && self.refSource.as_ref() == Some(k) {
            None
        } else {
            self.findKmer(k)
        }
    }
    fn createVertex(&mut self, env: &mut GraphContext, mut k: Kmer) -> HtsResult<usize> {
        let vertex = Vertex::newIn(env, &self.graph.objects, k.bases(), false)?;
        let id = self.graph.addVertex(env, vertex)?;
        self.trackKmer(k, id);
        Ok(id)
    }
    fn extendChainByOne(
        &mut self,
        env: &mut GraphContext,
        prev: usize,
        sequence: &Rc<[u8]>,
        kmerStart: i32,
        count: i32,
        isRef: bool,
    ) -> HtsResult<usize> {
        let pos = kmerStart + self.kmerSize - 1;
        for &e in self.outgoingEdgesOf(prev) {
            let target = self.getEdgeTarget(e);
            if self.vertices[target].getSuffix()?
                == *sequence
                    .get(pos as usize)
                    .ok_or_else(|| bounds(pos, sequence.len()))?
            {
                self.graph.edges[e].weight.incMultiplicity(count)?;
                return Ok(target);
            }
        }
        let k = Kmer::new(sequence.clone(), kmerStart, self.kmerSize)?;
        let v = match self.getNextKmerVertexForChainExtension(&k, isRef, prev)? {
            Some(v) => v,
            None => self.createVertex(env, k)?,
        };
        self.graph.addEdge(
            env,
            prev,
            v,
            MultiSampleEdge::new(isRef, count, self.numPruningSamples)?,
        )?;
        Ok(v)
    }
}

impl ReadThreadingGraph {
    pub(crate) fn removeChainsAndOrphans(
        &mut self,
        env: &mut GraphContext,
        remove: &[bool],
    ) -> HtsResult<()> {
        if !remove.iter().any(|&d| d) && !self.getSources().any(|i| self.isSink(i)) {
            return Ok(());
        }
        let ids = self.graph.removeChainsAndOrphans(env, remove)?;
        self.kmerToVertexMap.retain(|_, v| match ids[*v] {
            Some(i) => {
                *v = i;
                true
            }
            None => false,
        });
        if let Some(path) = self.referencePath.as_mut() {
            path.retain_mut(|v| match ids[*v] {
                Some(i) => {
                    *v = i;
                    true
                }
                None => false,
            });
        }
        Ok(())
    }
}

use crate::smith_waterman::{Alignment, CigarElement, Operator, OverhangStrategy, Parameters};
use std::collections::HashSet;

struct DanglingChainMergeHelper {
    danglingPath: Vec<usize>,
    referencePath: Vec<usize>,
    danglingPathString: Vec<u8>,
    referencePathString: Vec<u8>,
    cigar: Vec<CigarElement>,
}
impl DanglingChainMergeHelper {
    fn referenceLength(&self) -> usize {
        self.cigar
            .iter()
            .filter(|e| matches!(e.operator, Operator::Match | Operator::Deletion))
            .map(|e| e.length)
            .sum()
    }
    fn readLength(&self) -> usize {
        self.cigar
            .iter()
            .filter(|e| e.operator != Operator::Deletion)
            .map(|e| e.length)
            .sum()
    }
}

fn cigarIsOkayToMerge(
    cigar: &[CigarElement],
    requireFirstElementM: bool,
    requireLastElementM: bool,
) -> bool {
    !cigar.is_empty()
        && cigar.len() <= 3
        && (!requireFirstElementM || cigar[0].operator == Operator::Match)
        && (!requireLastElementM || cigar[cigar.len() - 1].operator == Operator::Match)
}

fn longestSuffixMatch(seq: &[u8], kmer: &[u8], refLength: usize) -> usize {
    seq[..refLength]
        .iter()
        .rev()
        .zip(kmer.iter().rev())
        .take_while(|(x, y)| x == y)
        .count()
}

fn bestPrefixMatchLegacy(
    path1: &[u8],
    path2: &[u8],
    maxIndex: usize,
    kmerSize: usize,
) -> Option<usize> {
    let maxMismatches = (maxIndex / kmerSize).max(1);
    let mut last = None;
    let mut mismatches = 0;
    for index in 0..maxIndex {
        if path1[index] != path2[index] {
            mismatches += 1;
            if mismatches > maxMismatches {
                return None;
            }
            last = Some(index);
        }
    }
    last
}

fn bestPrefixMatch(chain: &DanglingChainMergeHelper, minimum: usize) -> Option<(usize, usize)> {
    let mut refIdx = chain.referenceLength();
    let mut readIdx = chain.danglingPathString.len();
    'cigar: for e in chain.cigar.iter().rev() {
        if e.operator != Operator::Match {
            break;
        }
        for _ in 0..e.length {
            if chain.referencePathString[refIdx - 1] != chain.danglingPathString[readIdx - 1] {
                break 'cigar;
            }
            refIdx -= 1;
            readIdx -= 1;
        }
    }
    if chain.danglingPathString.len() - readIdx < minimum {
        return None;
    }
    Some((refIdx.checked_sub(1)?, readIdx.checked_sub(1)?))
}

impl ReadThreadingGraph {
    fn validateRecovery(
        &self,
        method: &str,
        pruneFactor: i32,
        minDanglingBranchLength: i32,
    ) -> HtsResult<()> {
        if pruneFactor < 0 {
            return Err(invalid(format!(
                "pruneFactor must be non-negative but was {pruneFactor}"
            )));
        }
        if minDanglingBranchLength < 0 {
            return Err(invalid(format!(
                "minDanglingBranchLength must be non-negative but was {minDanglingBranchLength}"
            )));
        }
        if !self.alreadyBuilt {
            return Err(Failure(
                3,
                format!(
                    "java.lang.IllegalStateException: {method} requires the graph be already built"
                ),
            ));
        }
        Ok(())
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
        self.recoverDanglingTailsWithAligner(
            env,
            pruneFactor,
            minDanglingBranchLength,
            recoverAll,
            minMatchingBases,
            |_, r, a, p, s| aligner(r, a, p, s).map_err(invalid),
            parameters,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn recoverDanglingTailsWithAligner(
        &mut self,
        env: &mut GraphContext,
        pruneFactor: i32,
        minDanglingBranchLength: i32,
        recoverAll: bool,
        minMatchingBases: i32,
        aligner: impl FnMut(
            &mut GraphContext,
            &[u8],
            &[u8],
            Parameters,
            OverhangStrategy,
        ) -> HtsResult<Alignment>,
        parameters: Parameters,
    ) -> HtsResult<()> {
        self.recoverDanglingTailsWithReferencePath(
            env, pruneFactor, minDanglingBranchLength, recoverAll, minMatchingBases,
            aligner, parameters, Self::getReferencePath,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn recoverDanglingTailsWithReferencePath(
        &mut self,
        env: &mut GraphContext,
        pruneFactor: i32,
        minDanglingBranchLength: i32,
        recoverAll: bool,
        minMatchingBases: i32,
        mut aligner: impl FnMut(
            &mut GraphContext,
            &[u8],
            &[u8],
            Parameters,
            OverhangStrategy,
        ) -> HtsResult<Alignment>,
        parameters: Parameters,
        path: impl Fn(&Self, usize, bool, Option<usize>) -> Vec<usize>,
    ) -> HtsResult<()> {
        self.validateRecovery("recoverDanglingTails", pruneFactor, minDanglingBranchLength)?;
        for v in 0..self.vertexSet().len() {
            if !self.isSink(v) || self.isRefSink(v) {
                continue;
            }
            let Some(alt) = self.findPathUpwardsToLowestCommonAncestor(v, pruneFactor, !recoverAll)
            else {
                continue;
            };
            if self.isRefSource(alt[0]) || alt.len() <= minDanglingBranchLength.max(1) as usize {
                continue;
            }
            let blocked = self.getHeaviestEdge(self.incomingEdgesOf(alt[1]))?;
            let reference = path(self, alt[0], false, Some(blocked));
            let chain = self.generateCigarAgainstReferencePath(
                env,
                alt,
                false,
                reference,
                &mut aligner,
                parameters,
            )?;
            if cigarIsOkayToMerge(&chain.cigar, false, true) {
                self.mergeDanglingTail(env, &chain, minMatchingBases)?;
            }
        }
        Ok(())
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
        self.recoverDanglingHeadsWithAligner(
            env,
            pruneFactor,
            minDanglingBranchLength,
            recoverAll,
            minMatchingBases,
            |_, r, a, p, s| aligner(r, a, p, s).map_err(invalid),
            parameters,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn recoverDanglingHeadsWithAligner(
        &mut self,
        env: &mut GraphContext,
        pruneFactor: i32,
        minDanglingBranchLength: i32,
        recoverAll: bool,
        minMatchingBases: i32,
        aligner: impl FnMut(
            &mut GraphContext,
            &[u8],
            &[u8],
            Parameters,
            OverhangStrategy,
        ) -> HtsResult<Alignment>,
        parameters: Parameters,
    ) -> HtsResult<()> {
        self.recoverDanglingHeadsWithReferencePath(
            env, pruneFactor, minDanglingBranchLength, recoverAll, minMatchingBases,
            aligner, parameters, Self::getReferencePath,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn recoverDanglingHeadsWithReferencePath(
        &mut self,
        env: &mut GraphContext,
        pruneFactor: i32,
        minDanglingBranchLength: i32,
        recoverAll: bool,
        minMatchingBases: i32,
        mut aligner: impl FnMut(
            &mut GraphContext,
            &[u8],
            &[u8],
            Parameters,
            OverhangStrategy,
        ) -> HtsResult<Alignment>,
        parameters: Parameters,
        path: impl Fn(&Self, usize, bool, Option<usize>) -> Vec<usize>,
    ) -> HtsResult<()> {
        self.validateRecovery("recoverDanglingHeads", pruneFactor, minDanglingBranchLength)?;
        // New sources introduced by extension are not candidates in this pass.
        let heads: Vec<_> = self
            .getSources()
            .filter(|&v| !self.isRefSource(v))
            .collect();
        for v in heads {
            if !self.isSource(v) {
                return Err(Failure(3,format!("java.lang.IllegalStateException: Attempting to recover a dangling head for {} but it has in-degree > 0",self.vertexSet()[v])));
            }
            let Some(alt) = self.findPathDownwardsToHighestCommonDescendantOfReference(
                v,
                pruneFactor,
                !recoverAll,
            ) else {
                continue;
            };
            if self.isRefSink(alt[0]) || alt.len() <= minDanglingBranchLength as usize {
                continue;
            }
            let reference = path(self, alt[0], true, None);
            let chain = self.generateCigarAgainstReferencePath(
                env,
                alt,
                true,
                reference,
                &mut aligner,
                parameters,
            )?;
            if cigarIsOkayToMerge(&chain.cigar, true, false) {
                self.mergeDanglingHead(env, chain, minMatchingBases)?;
            }
        }
        Ok(())
    }

    fn getHeaviestEdge(&self, edges: &[usize]) -> HtsResult<usize> {
        // Stream.max retains the first edge when multiplicities tie.
        edges
            .iter()
            .copied()
            .reduce(|a, b| {
                if self.edges[b].weight.getMultiplicity() > self.edges[a].weight.getMultiplicity() {
                    b
                } else {
                    a
                }
            })
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.util.NoSuchElementException: No value present".to_owned(),
                )
            })
    }

    fn hasIncidentRefEdge(&self, v: usize) -> bool {
        self.incomingEdgesOf(v)
            .iter()
            .any(|&e| self.edges[e].weight.isRef())
    }
    fn findPathUpwardsToLowestCommonAncestor(
        &self,
        v: usize,
        pruneFactor: i32,
        giveUpAtBranch: bool,
    ) -> Option<Vec<usize>> {
        self.findPath(
            v,
            pruneFactor,
            |u| {
                if giveUpAtBranch {
                    self.incomingEdgesOf(u).len() != 1 || self.outgoingEdgesOf(u).len() >= 2
                } else {
                    self.hasIncidentRefEdge(u) || self.isSource(u)
                }
            },
            |u| self.outgoingEdgesOf(u).len() > 1 && (giveUpAtBranch || self.hasIncidentRefEdge(u)),
            |u| self.incomingEdgesOf(u),
            |e| self.getEdgeSource(e),
        )
    }
    fn findPathDownwardsToHighestCommonDescendantOfReference(
        &self,
        v: usize,
        pruneFactor: i32,
        giveUpAtBranch: bool,
    ) -> Option<Vec<usize>> {
        self.findPath(
            v,
            pruneFactor,
            |u| {
                self.isReferenceNode(u)
                    || self.isSink(u)
                    || (giveUpAtBranch && self.outgoingEdgesOf(u).len() != 1)
            },
            |u| self.isReferenceNode(u),
            |u| self.outgoingEdgesOf(u),
            |e| self.getEdgeTarget(e),
        )
    }
    fn findPath<'a>(
        &'a self,
        mut v: usize,
        pruneFactor: i32,
        done: impl Fn(usize) -> bool,
        returnPath: impl Fn(usize) -> bool,
        edges: impl Fn(usize) -> &'a [usize],
        nextNode: impl Fn(usize) -> usize,
    ) -> Option<Vec<usize>> {
        let mut path = Vec::new();
        let mut visited = HashSet::new();
        while !done(v) {
            let edge = self.getHeaviestEdge(edges(v)).ok()?;
            if self.edges[edge].weight.getPruningMultiplicity() < pruneFactor {
                path.clear();
            } else {
                visited.insert(v);
                path.push(v);
            }
            v = nextNode(edge);
            if visited.contains(&v) {
                eprintln!("Dangling End recovery killed because of a loop (findPath)");
                return None;
            }
        }
        path.push(v);
        path.reverse();
        returnPath(v).then_some(path)
    }

    fn getReferencePath(
        &self,
        start: usize,
        upwards: bool,
        blacklistedEdge: Option<usize>,
    ) -> Vec<usize> {
        let mut path = Vec::new();
        let mut current = Some(start);
        while let Some(v) = current {
            path.push(v);
            current = if upwards {
                self.getPrevReferenceVertex(v)
            } else {
                self.getNextReferenceVertex(v, true, blacklistedEdge)
            };
        }
        path
    }
    fn getBasesForPath(&self, path: &[usize], expandSource: bool) -> HtsResult<Vec<u8>> {
        let mut bases = Vec::with_capacity(path.len());
        for &v in path {
            let node = &self.vertices[v];
            if expandSource && self.isSource(v) {
                bases.extend(node.getSequence().iter().rev());
            } else {
                bases.push(node.getSuffix()?);
            }
        }
        Ok(bases)
    }
    fn generateCigarAgainstReferencePath(
        &self,
        env: &mut GraphContext,
        alt: Vec<usize>,
        upwards: bool,
        reference: Vec<usize>,
        aligner: &mut impl FnMut(
            &mut GraphContext,
            &[u8],
            &[u8],
            Parameters,
            OverhangStrategy,
        ) -> HtsResult<Alignment>,
        parameters: Parameters,
    ) -> HtsResult<DanglingChainMergeHelper> {
        let refBases = self.getBasesForPath(&reference, upwards)?;
        let altBases = self.getBasesForPath(&alt, upwards)?;
        let mut cigar = aligner(
            env,
            &refBases,
            &altBases,
            parameters,
            OverhangStrategy::LeadingIndel,
        )?
        .cigar;
        if cigar
            .last()
            .is_some_and(|e| e.operator == Operator::Deletion)
        {
            cigar.pop();
        }
        Ok(DanglingChainMergeHelper {
            danglingPath: alt,
            referencePath: reference,
            danglingPathString: altBases,
            referencePathString: refBases,
            cigar,
        })
    }

    fn mergeDanglingTail(
        &mut self,
        env: &mut GraphContext,
        c: &DanglingChainMergeHelper,
        minimum: i32,
    ) -> HtsResult<()> {
        let refLen = c.referenceLength();
        let suffix = longestSuffixMatch(&c.referencePathString, &c.danglingPathString, refLen)
            .min(c.cigar.last().unwrap().length);
        if suffix < (if minimum < 0 { 1 } else { minimum as usize }) {
            return Ok(());
        }
        let altIndex = c.readLength().saturating_sub(suffix + 1);
        let deletion =
            c.cigar[0].operator == Operator::Deletion && c.cigar[0].length + suffix == refLen;
        let refIndex = refLen - suffix + usize::from(deletion);
        if refIndex == 0 {
            return Ok(());
        }
        let source = *c
            .danglingPath
            .get(altIndex)
            .ok_or_else(|| bounds(altIndex as i32, c.danglingPath.len()))?;
        let target = *c
            .referencePath
            .get(refIndex)
            .ok_or_else(|| bounds(refIndex as i32, c.referencePath.len()))?;
        let e = MultiSampleEdge::new(false, 1, self.numPruningSamples)?;
        self.graph.addEdge(env, source, target, e)?;
        Ok(())
    }

    fn mergeDanglingHead(
        &mut self,
        env: &mut GraphContext,
        mut c: DanglingChainMergeHelper,
        minimum: i32,
    ) -> HtsResult<()> {
        let indexes = if minimum < 0 {
            bestPrefixMatchLegacy(
                &c.referencePathString,
                &c.danglingPathString,
                c.cigar[0].length,
                self.kmerSize as usize,
            )
            .map(|i| (i, i))
        } else {
            bestPrefixMatch(&c, minimum as usize)
        };
        let Some((r, a)) = indexes else { return Ok(()) };
        if r == 0 || a == 0 || r + 1 >= c.referencePath.len() {
            return Ok(());
        }
        if a >= c.danglingPath.len() {
            let n = a - c.danglingPath.len() + 2;
            if !self.extendDanglingPathAgainstReference(env, &mut c, n)? {
                return Ok(());
            }
        }
        let e = MultiSampleEdge::new(false, 1, self.numPruningSamples)?;
        self.graph
            .addEdge(env, c.referencePath[r + 1], c.danglingPath[a], e)?;
        Ok(())
    }

    fn extendDanglingPathAgainstReference(
        &mut self,
        env: &mut GraphContext,
        c: &mut DanglingChainMergeHelper,
        n: usize,
    ) -> HtsResult<bool> {
        let index = (c.danglingPath.len() - 1 + n + c.referenceLength())
            .checked_sub(c.readLength())
            .ok_or_else(|| bounds(-1, c.referencePath.len()))?;
        if index >= c.referencePath.len() {
            return Ok(false);
        }
        let source = c.danglingPath.pop().unwrap();
        let refSequence = self.vertices[c.referencePath[index]].getSequence();
        let mut joined = refSequence
            .get(..n)
            .ok_or_else(|| bounds(refSequence.len() as i32, refSequence.len()))?
            .to_vec();
        joined.extend_from_slice(self.vertices[source].getSequence());
        let edge = self.getHeaviestEdge(self.outgoingEdgesOf(source))?;
        let old = self.graph.removeEdge(env, edge)?;
        let mut prev = old.target;
        for i in (1..=n).rev() {
            let bases = Rc::from(&joined[i..i + self.kmerSize as usize]);
            let vertex = Vertex::newIn(env, &self.graph.objects, bases, false)?;
            let v = self.graph.addVertex(env, vertex)?;
            // setMultiplicity changes the total, leaving the queue initialized
            // by the edge factory at one for the new vertex.
            let mut weight = MultiSampleEdge::new(false, 1, self.numPruningSamples)?;
            weight.setMultiplicity(old.weight.getMultiplicity())?;
            self.graph.addEdge(env, v, prev, weight)?;
            c.danglingPath.push(v);
            prev = v;
        }
        Ok(true)
    }
}

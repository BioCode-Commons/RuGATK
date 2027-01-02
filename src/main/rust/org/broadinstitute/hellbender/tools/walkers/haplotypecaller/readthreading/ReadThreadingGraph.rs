//! Read-threading storage shared by the ordinary and junction graph builders.
#![allow(non_snake_case)]
use crate::base_vertex::GraphContext;
use crate::{
    abstract_read_threading_graph::SequenceForKmers,
    base_graph::BaseGraph,
    failure::{Failure, HtsResult},
    kmer::{byteHash, Kmer},
    multi_de_bruijn_vertex::MultiDeBruijnVertex,
    seq_vertex::SeqVertex,
};
use std::{
    collections::{HashMap, HashSet},
    fmt,
    ops::Deref,
};
pub struct ReadThreadingGraph {
    pub(crate) graph: BaseGraph<MultiDeBruijnVertex>,
    pub(crate) kmerSize: i32,
    pub(crate) minBaseQualityToUseInAssembly: i8,
    pub(crate) numPruningSamples: i32,
    pub(crate) pending: Vec<(Option<String>, Vec<SequenceForKmers>)>,
    pub(crate) kmerToVertexMap: HashMap<Kmer, usize>,
    pub(crate) referencePath: Option<Vec<usize>>,
    pub(crate) refSource: Option<Kmer>,
    pub(crate) alreadyBuilt: bool,
    pub(crate) linked: bool,
    pub(crate) startThreadingOnlyAtExistingVertex: bool,
    nonUniqueKmers: HashSet<Kmer>,
}
impl Deref for ReadThreadingGraph {
    type Target = BaseGraph<MultiDeBruijnVertex>;
    fn deref(&self) -> &Self::Target {
        &self.graph
    }
}
impl ReadThreadingGraph {
    pub fn getReferenceSourceVertex(&self) -> Option<usize> {
        if self.linked {
            self.referencePath()?.first().copied()
        } else {
            self.graph.getReferenceSourceVertex()
        }
    }
    pub fn getReferenceSinkVertex(&self) -> Option<usize> {
        if self.linked {
            self.referencePath()?.last().copied()
        } else {
            self.graph.getReferenceSinkVertex()
        }
    }
    pub fn new(env: &mut GraphContext, kmerSize: i32) -> HtsResult<Self> {
        Self::withOptions(env, kmerSize, 6, 1)
    }
    pub fn withOptions(
        env: &mut GraphContext,
        kmerSize: i32,
        minBaseQualityToUseInAssembly: i8,
        numPruningSamples: i32,
    ) -> HtsResult<Self> {
        Ok(Self {
            graph: BaseGraph::new(env, kmerSize)?,
            kmerSize,
            minBaseQualityToUseInAssembly,
            numPruningSamples,
            pending: vec![],
            kmerToVertexMap: HashMap::new(),
            referencePath: None,
            refSource: None,
            alreadyBuilt: false,
            linked: false,
            startThreadingOnlyAtExistingVertex: false,
            nonUniqueKmers: HashSet::new(),
        })
    }
    pub(crate) fn preprocessReads(&mut self) -> HtsResult<()> {
        if self.linked {
            return Ok(());
        }
        self.nonUniqueKmers =
            Self::determineNonUniques(self.kmerSize, self.pending.iter().flat_map(|(_, s)| s))?;
        Ok(())
    }
    pub fn isLowQualityGraph(&self) -> bool {
        if self.linked {
            return false;
        }
        (self.nonUniqueKmers.len() as i32).wrapping_mul(4) > self.kmerToVertexMap.len() as i32
    }
    pub(crate) fn trackKmer(&mut self, kmer: Kmer, vertex: usize) {
        if !self.nonUniqueKmers.contains(&kmer) {
            self.kmerToVertexMap.entry(kmer).or_insert(vertex);
        }
    }
    pub(crate) fn isThreadingStart(
        &self,
        kmer: &Kmer,
        startThreadingOnlyAtExistingVertex: bool,
    ) -> bool {
        // In the upstream linked graph the separate 'kmers' set is never populated.
        if self.linked {
            return !startThreadingOnlyAtExistingVertex;
        }
        if startThreadingOnlyAtExistingVertex {
            self.kmerToVertexMap.contains_key(kmer)
        } else {
            !self.nonUniqueKmers.contains(kmer)
        }
    }
    fn determineNonUniques<'a>(
        kmerSize: i32,
        seqs: impl Iterator<Item = &'a SequenceForKmers>,
    ) -> HtsResult<HashSet<Kmer>> {
        let mut out = HashSet::new();
        for seq in seqs {
            out.extend(Self::determineNonUniqueKmers(seq, kmerSize)?);
        }
        Ok(out)
    }
    pub fn determineNonUniqueKmers(seq: &SequenceForKmers, kmerSize: i32) -> HtsResult<Vec<Kmer>> {
        // The upstream loop begins at zero even if a low-quality prefix was skipped by addRead.
        // Iteration order comes exclusively from the scan, never from the hash table.
        let last = seq.stop.wrapping_sub(kmerSize);
        if kmerSize > 0 && (0..256).contains(&last) && seq.stop as usize <= seq.sequence.len() {
            // At most 256 windows in 512 slots. Store offsets, comparing
            // the actual bytes on collision. Only repeats escape the scan.
            let mut slots = [0u16; 512];
            let mut out = Vec::new();
            let bases = &seq.sequence[..seq.stop as usize];
            let len = kmerSize as usize;
            let factor = 31i32.wrapping_pow(kmerSize as u32);
            let mut hash = byteHash(&bases[..len], 0);
            for (i, window) in bases.windows(len).enumerate() {
                if i != 0 {
                    // Java byteHash uses signed bytes and wraps at 32 bits.
                    let old = bases[i - 1] as i8 as i32;
                    hash = hash.wrapping_mul(31)
                        .wrapping_sub(old.wrapping_mul(factor))
                        .wrapping_add(window[len - 1] as i8 as i32);
                }
                let mut slot = ((hash as u32).wrapping_mul(0x9e37_79b9) >> 23) as usize;
                loop {
                    let entry = slots[slot];
                    if entry == 0 {
                        slots[slot] = (i + 1) as u16;
                        break;
                    }
                    let start = usize::from(entry) - 1;
                    if window == &bases[start..start + len] {
                        out.push(Kmer::new(seq.sequence.clone(), i as i32, kmerSize)?);
                        break;
                    }
                    slot = (slot + 1) & 511;
                }
            }
            return Ok(out);
        }
        // Preserve constructor checks for invalid ranges and use the
        // unbounded set for long reads and reference sequences.
        let mut seen = HashSet::new();
        let mut out = vec![];
        for i in 0..=last {
            let k = Kmer::new(seq.sequence.clone(), i, kmerSize)?;
            if !seen.insert(k.clone()) {
                out.push(k);
            }
        }
        Ok(out)
    }
    pub fn toSequenceGraph(&mut self, env: &mut GraphContext) -> HtsResult<BaseGraph<SeqVertex>> {
        if self.linked {
            return Err(Failure(
                3,
                "Cannot construct a sequence graph using JunctionTreeLinkedDeBruijnGraph".into(),
            ));
        }
        self.buildGraphIfNecessary(env)?;
        self.graph.toSequenceGraph(env)
    }
    pub(crate) fn getNextKmerVertexForChainExtension(
        &self,
        kmer: &Kmer,
        isRef: bool,
        prev: usize,
    ) -> HtsResult<Option<usize>> {
        if self.linked {
            return Ok(self.findKmer(kmer));
        }
        let target = self.getKmerVertex(kmer, false);
        if let (true, Some(i)) = (isRef, target) {
            return Err(Failure(3,format!("java.lang.IllegalStateException: Found a unique vertex to merge into the reference graph {} -> {}",self.vertices[prev],self.vertices[i])));
        }
        Ok(target)
    }
}
impl fmt::Display for ReadThreadingGraph {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "ReadThreadingAssembler{{kmerSize={}}}", self.kmerSize)
    }
}

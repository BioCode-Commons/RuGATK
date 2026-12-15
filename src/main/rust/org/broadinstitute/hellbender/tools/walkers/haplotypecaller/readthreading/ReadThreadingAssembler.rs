//! Standard sequence-graph assembly through read-threading graph cleanup.
//! The continuation handles sequence-graph simplification and path finding.
#![allow(non_snake_case)]
use crate::{
    abstract_read_threading_graph::SequenceForKmers, adaptive_chain_pruner::AdaptiveChainPruner,
    assembly_based_caller_utils::AssemblyRead, chain_pruner::ChainPruner, kmer::invalid,
    low_weight_chain_pruner::LowWeightChainPruner,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection,
    read_threading_graph::ReadThreadingGraph, reference_types::HtsResult,
};
use jni::JNIEnv;
use std::{fmt, rc::Rc};
const KMER_SIZE_ITERATION_INCREASE: i32 = 10;
const MAX_KMER_ITERATIONS_TO_ATTEMPT: i32 = 6;
pub struct ReadThreadingAssembler {
    kmerSizes: Vec<i32>,
    dontIncreaseKmerSizesForCycles: bool,
    allowNonUniqueKmersInRef: bool,
    numPruningSamples: i32,
    pruneBeforeCycleCounting: bool,
    minBaseQualityToUseInAssembly: i8,
    pruneFactor: i32,
    minDanglingBranchLength: i32,
    minMatchingBasesToDanglingEndRecovery: i32,
    danglingEndSWParameters: crate::smith_waterman::Parameters,
    removePathsNotConnectedToRef: bool,
    chainPruner: Box<dyn ChainPruner>,
    recoverDanglingBranches: bool,
    recoverAllDanglingBranches: bool,
}
/// A short reference produces a non-null FAILED result, which stops retries.
/// A rejected graph (e.g. a cycle) instead returns None and may be retried.
pub enum GraphAttempt<T> {
    Failed,
    Assembled(T),
}
struct CorrectedRead {
    read: AssemblyRead,
    bases: Rc<[u8]>,
}
impl ReadThreadingAssembler {
    pub fn new(
        args: &ReadThreadingAssemblerArgumentCollection,
        useAdaptivePruning: bool,
    ) -> HtsResult<Self> {
        if args.maxNumHaplotypesInPopulation < 1 {
            return Err(invalid(format!(
                "numBestHaplotypesPerGraph should be >= 1 but got {}",
                args.maxNumHaplotypesInPopulation
            )));
        }
        let mut kmerSizes = args.kmerSizes.clone();
        kmerSizes.sort_unstable();
        let chainPruner: Box<dyn ChainPruner> = if useAdaptivePruning {
            Box::new(AdaptiveChainPruner::new(
                args.initialErrorRateForPruning,
                args.pruningLogOddsThreshold,
                args.pruningSeedingLogOddsThreshold,
                args.maxUnprunedVariants,
            )?)
        } else {
            Box::new(LowWeightChainPruner::new(args.minPruneFactor)?)
        };
        Ok(Self {
            kmerSizes,
            dontIncreaseKmerSizesForCycles: args.dontIncreaseKmerSizesForCycles,
            allowNonUniqueKmersInRef: args.allowNonUniqueKmersInRef,
            numPruningSamples: args.numPruningSamples,
            pruneBeforeCycleCounting: !args.enableLegacyGraphCycleDetection,
            pruneFactor: if useAdaptivePruning {
                0
            } else {
                args.minPruneFactor
            },
            minDanglingBranchLength: args.minDanglingBranchLength,
            minMatchingBasesToDanglingEndRecovery: args.minMatchingBasesToDanglingEndRecovery,
            danglingEndSWParameters: crate::smith_waterman::STANDARD_NGS,
            removePathsNotConnectedToRef: true,
            chainPruner,
            minBaseQualityToUseInAssembly: 10,
            recoverDanglingBranches: true,
            recoverAllDanglingBranches: false,
        })
    }
    pub fn getMinBaseQualityToUseInAssembly(&self) -> i8 {
        self.minBaseQualityToUseInAssembly
    }
    pub fn setMinBaseQualityToUseInAssembly(&mut self, q: i8) {
        self.minBaseQualityToUseInAssembly = q
    }
    pub fn setRecoverDanglingBranches(&mut self, value: bool) {
        self.recoverDanglingBranches = value
    }
    pub fn isRecoverDanglingBranches(&self) -> bool {
        self.recoverDanglingBranches
    }
    pub fn setRecoverAllDanglingBranches(&mut self, value: bool) {
        self.recoverAllDanglingBranches = value;
        self.recoverDanglingBranches = true;
    }
    fn arrayMaxInt(array: &[i32]) -> HtsResult<i32> {
        array
            .iter()
            .copied()
            .max()
            .ok_or_else(|| invalid("Array size cannot be 0!"))
    }
    pub fn getExpandedKmerList(&self) -> HtsResult<Vec<i32>> {
        let mut all = self.kmerSizes.clone();
        if !self.dontIncreaseKmerSizesForCycles {
            let mut k = Self::arrayMaxInt(&self.kmerSizes)?;
            for _ in 0..MAX_KMER_ITERATIONS_TO_ATTEMPT {
                k = k.wrapping_add(KMER_SIZE_ITERATION_INCREASE);
                all.push(k);
            }
        }
        Ok(all)
    }
    /// Accepts region reads after optional error correction. The same clipped
    /// read is shared by every k-mer attempt for this region.
    pub fn runLocalAssembly<T>(
        &self,
        env: &mut JNIEnv,
        reads: Vec<AssemblyRead>,
        refHaplotype: Rc<[u8]>,
        finish: impl FnMut(&mut JNIEnv, &mut ReadThreadingGraph) -> HtsResult<T>,
    ) -> HtsResult<Vec<GraphAttempt<T>>> {
        let corrected = reads
            .into_iter()
            .map(|read| {
                let read = read.hardClipSoftClippedBases()?;
                Ok(CorrectedRead {
                    bases: read.getBases().into(),
                    read,
                })
            })
            .collect::<HtsResult<Vec<_>>>()?;
        self.assemble(env, &corrected, &refHaplotype, finish)
    }
    fn assemble<T>(
        &self,
        env: &mut JNIEnv,
        reads: &[CorrectedRead],
        reference: &Rc<[u8]>,
        mut finish: impl FnMut(&mut JNIEnv, &mut ReadThreadingGraph) -> HtsResult<T>,
    ) -> HtsResult<Vec<GraphAttempt<T>>> {
        let mut results = vec![];
        for &k in &self.kmerSizes {
            let attempt = self.createGraph(
                env,
                reads,
                reference,
                k,
                (
                    self.dontIncreaseKmerSizesForCycles,
                    self.allowNonUniqueKmersInRef,
                ),
                &mut finish,
            )?;
            results.extend(attempt);
        }
        if results.is_empty() && !self.dontIncreaseKmerSizesForCycles {
            let mut k = Self::arrayMaxInt(&self.kmerSizes)?;
            for i in 1..=MAX_KMER_ITERATIONS_TO_ATTEMPT {
                k = k.wrapping_add(KMER_SIZE_ITERATION_INCREASE);
                let last = i == MAX_KMER_ITERATIONS_TO_ATTEMPT;
                if let Some(attempt) =
                    self.createGraph(env, reads, reference, k, (last, last), &mut finish)?
                {
                    results.push(attempt);
                    break;
                }
            }
        }
        Ok(results)
    }
    fn createGraph<T>(
        &self,
        env: &mut JNIEnv,
        reads: &[CorrectedRead],
        reference: &Rc<[u8]>,
        k: i32,
        (allowLowComplexityGraphs, allowNonUniqueKmersInRef): (bool, bool),
        finish: &mut impl FnMut(&mut JNIEnv, &mut ReadThreadingGraph) -> HtsResult<T>,
    ) -> HtsResult<Option<GraphAttempt<T>>> {
        let n = reference.len() as i32;
        if n < k {
            return Ok(Some(GraphAttempt::Failed));
        }
        if !allowNonUniqueKmersInRef {
            let seq = SequenceForKmers::new("ref".to_owned(), reference.clone(), 0, n, 1, true)?;
            if !ReadThreadingGraph::determineNonUniqueKmers(&seq, k)?.is_empty() {
                return Ok(None);
            }
        }
        let mut graph = ReadThreadingGraph::withOptions(
            env,
            k,
            self.minBaseQualityToUseInAssembly,
            self.numPruningSamples,
        )?;
        graph.setThreadingStartOnlyAtExistingVertex(!self.recoverDanglingBranches);
        graph.addSequence("ref".to_owned(), reference.clone(), 1, true)?;
        for r in reads {
            graph.addRead(
                r.read.getName(),
                r.read.getSampleName(),
                r.bases.clone(),
                r.read.getBaseQualities(),
            )?;
        }
        graph.buildGraphIfNecessary(env)?;
        if self.pruneBeforeCycleCounting {
            self.chainPruner.pruneLowWeightChains(env, &mut graph)?;
        }
        if graph.hasCycles(env)? || (!allowLowComplexityGraphs && graph.isLowQualityGraph()) {
            return Ok(None);
        }
        if !self.pruneBeforeCycleCounting {
            self.chainPruner.pruneLowWeightChains(env, &mut graph)?;
        }
        let result = self.getAssemblyResult(env, &mut graph, finish)?;
        if self.recoverAllDanglingBranches && graph.hasCycles(env)? {
            return Ok(None);
        }
        Ok(Some(GraphAttempt::Assembled(result)))
    }
    pub fn setRemovePathsNotConnectedToRef(&mut self, remove: bool) {
        self.removePathsNotConnectedToRef = remove;
    }
    pub fn setDanglingEndSWParameters(&mut self, p: crate::smith_waterman::Parameters) {
        self.danglingEndSWParameters = p;
    }
    fn getAssemblyResult<T>(
        &self,
        env: &mut JNIEnv,
        graph: &mut ReadThreadingGraph,
        finish: &mut impl FnMut(&mut JNIEnv, &mut ReadThreadingGraph) -> HtsResult<T>,
    ) -> HtsResult<T> {
        if self.recoverDanglingBranches {
            graph.recoverDanglingTails(
                env,
                self.pruneFactor,
                self.minDanglingBranchLength,
                self.recoverAllDanglingBranches,
                self.minMatchingBasesToDanglingEndRecovery,
                crate::smith_waterman::align,
                self.danglingEndSWParameters,
            )?;
            graph.recoverDanglingHeads(
                env,
                self.pruneFactor,
                self.minDanglingBranchLength,
                self.recoverAllDanglingBranches,
                self.minMatchingBasesToDanglingEndRecovery,
                crate::smith_waterman::align,
                self.danglingEndSWParameters,
            )?;
        }
        if self.removePathsNotConnectedToRef {
            graph.removePathsNotConnectedToRef(env)?;
        }
        finish(env, graph)
    }
}
impl fmt::Display for ReadThreadingAssembler {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(
            f,
            "ReadThreadingAssembler{{kmerSizes={:?}}}",
            self.kmerSizes
        )
    }
}

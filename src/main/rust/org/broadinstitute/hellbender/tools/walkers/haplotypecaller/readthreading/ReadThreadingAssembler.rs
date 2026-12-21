//! Standard read-threading and sequence graph assembly with haplotype path finding.
#![allow(non_snake_case)]
use crate::{
    abstract_read_threading_graph::SequenceForKmers,
    adaptive_chain_pruner::AdaptiveChainPruner,
    assembly_based_caller_utils::AssemblyRead,
    assembly_result::{AssemblyResult, SharedHaplotype, SharedHaplotypes, Status},
    assembly_result_set::AssemblyResultSet,
    base_edge::BaseEdge,
    chain_pruner::ChainPruner,
    cigar_utils::{calculateCigarWithAligner, CigarElement},
    haplotype::Haplotype,
    kmer::invalid,
    low_weight_chain_pruner::LowWeightChainPruner,
    multi_sample_edge::MultiSampleEdge,
    read_error_corrector::ReadErrorCorrector,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection,
    read_threading_graph::ReadThreadingGraph,
    reference_types::HtsResult,
    seq_graph::SeqGraph,
    seq_vertex::SeqVertex,
    simple_interval::SimpleInterval,
    smith_waterman::{OverhangStrategy, Parameters},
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
    numBestHaplotypesPerGraph: i32,
    danglingEndSWParameters: crate::smith_waterman::Parameters,
    removePathsNotConnectedToRef: bool,
    chainPruner: Box<dyn ChainPruner>,
    recoverDanglingBranches: bool,
    recoverAllDanglingBranches: bool,
    pub(crate) flowAssemblyCollapseHKerSize: i32,
    pub(crate) flowAssemblyCollapsePartialMode: bool,
    pub(crate) collapseLogger: std::cell::OnceCell<jni::objects::GlobalRef>,
    pub(crate) pileupErrorCorrectionLogOdds: f64,
    pub(crate) errorCorrectReads: bool,
    pub(crate) kmerLengthForReadErrorCorrection: i32,
    pub(crate) minObservationsForKmerToBeSolid: i32,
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
            numBestHaplotypesPerGraph: args.maxNumHaplotypesInPopulation,
            danglingEndSWParameters: crate::smith_waterman::STANDARD_NGS,
            removePathsNotConnectedToRef: true,
            chainPruner,
            minBaseQualityToUseInAssembly: 10,
            recoverDanglingBranches: true,
            recoverAllDanglingBranches: false,
            flowAssemblyCollapseHKerSize: 0,
            flowAssemblyCollapsePartialMode: false,
            collapseLogger: std::cell::OnceCell::new(),
            pileupErrorCorrectionLogOdds: args.pileupErrorCorrectionLogOdds,
            errorCorrectReads: args.errorCorrectReads,
            kmerLengthForReadErrorCorrection: args.kmerLengthForReadErrorCorrection,
            minObservationsForKmerToBeSolid: args.minObservationsForKmerToBeSolid,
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
        self.runWithGraph(env, reads, refHaplotype, None, finish, |value, _| Ok(value))
    }

    /// Assemble cleaned sequence graphs, retaining the threading graph for
    /// downstream callers. This is the ordinary generateSeqGraph branch.
    pub fn assembleSequenceGraphs(
        &self,
        env: &mut JNIEnv,
        reads: Vec<AssemblyRead>,
        refHaplotype: Rc<[u8]>,
    ) -> HtsResult<Vec<AssemblyResult>> {
        self.assembleSequenceGraphsWithAligner(env, reads, refHaplotype, None)
    }

    fn assembleSequenceGraphsWithAligner(
        &self,
        env: &mut JNIEnv,
        reads: Vec<AssemblyRead>,
        refHaplotype: Rc<[u8]>,
        aligner: Option<&mut crate::smith_waterman_aligner::SmithWatermanAligner>,
    ) -> HtsResult<Vec<AssemblyResult>> {
        self.runWithGraph(
            env,
            reads,
            refHaplotype,
            aligner,
            |env, rtgraph| {
                let mut graph = rtgraph.toSequenceGraph(env)?;
                graph.cleanNonRefPaths(env)?;
                let status = Self::cleanupSeqGraph(env, &mut graph)?;
                Ok((status, graph))
            },
            |(status, graph), rtgraph| AssemblyResult::new(status, Some(graph), Some(rtgraph)),
        )?
        .into_iter()
        .map(|attempt| match attempt {
            GraphAttempt::Failed => AssemblyResult::new(Status::FAILED, None, None),
            GraphAttempt::Assembled(result) => Ok(result),
        })
        .collect()
    }

    fn cleanupSeqGraph(env: &mut JNIEnv, seqGraph: &mut SeqGraph) -> HtsResult<Status> {
        seqGraph.zipLinearChains(env)?;
        seqGraph.removeSingletonOrphanVertices(env)?;
        seqGraph.removeVerticesNotConnectedToRefRegardlessOfEdgeDirection(env)?;
        seqGraph.simplifyGraph(env)?;
        if seqGraph.getReferenceSourceVertex().is_none()
            || seqGraph.getReferenceSinkVertex().is_none()
        {
            return Ok(Status::JUST_ASSEMBLED_REFERENCE);
        }
        seqGraph.removePathsNotConnectedToRef(env)?;
        seqGraph.simplifyGraph(env)?;
        if seqGraph.vertexSet().len() == 1 {
            // GATK retains a second, empty vertex so the reference-only
            // graph still has distinct start and end points for path finding.
            let dummy = SeqVertex::newIn(env, &seqGraph.objects, Rc::from([]))?;
            let id = seqGraph.addVertex(env, dummy)?;
            seqGraph.addEdge(
                env,
                0,
                id,
                MultiSampleEdge::fromBaseEdge(BaseEdge::new(true, 0)?),
            )?;
        }
        Ok(Status::ASSEMBLED_SOME_VARIATION)
    }
    fn runWithGraph<T, R>(
        &self,
        env: &mut JNIEnv,
        reads: Vec<AssemblyRead>,
        refHaplotype: Rc<[u8]>,
        mut aligner: Option<&mut crate::smith_waterman_aligner::SmithWatermanAligner>,
        mut finish: impl FnMut(&mut JNIEnv, &mut ReadThreadingGraph) -> HtsResult<T>,
        retain: impl Fn(T, ReadThreadingGraph) -> HtsResult<R>,
    ) -> HtsResult<Vec<GraphAttempt<R>>> {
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
        self.assemble(env, &corrected, &refHaplotype, |env, mut graph| {
            let value = self.getAssemblyResult(env, &mut graph, aligner.as_deref_mut(), &mut finish)?;
            // Recheck for cycles after recovery and simplification, before
            // keeping either graph. Discarding an attempt permits a retry.
            if self.recoverAllDanglingBranches && graph.hasCycles(env)? {
                return Ok(None);
            }
            retain(value, graph).map(Some)
        })
    }
    /// The generateSeqGraph && justReturnRawGraph branch of assemble.
    /// Returns graph results before cleanNonRefPaths or any simplification.
    /// Rejected k-mers are absent; short references contribute FAILED results.
    pub fn assembleRawSequenceGraphs(
        &self,
        env: &mut JNIEnv,
        reads: Vec<AssemblyRead>,
        refHaplotype: Rc<[u8]>,
    ) -> HtsResult<Vec<AssemblyResult>> {
        self.runLocalAssembly(env, reads, refHaplotype, |env, g| g.toSequenceGraph(env))?
            .into_iter()
            .map(|result| match result {
                GraphAttempt::Failed => AssemblyResult::new(Status::FAILED, None, None),
                GraphAttempt::Assembled(seq) => {
                    AssemblyResult::new(Status::ASSEMBLED_SOME_VARIATION, Some(seq), None)
                }
            })
            .collect()
    }
    fn assemble<T>(
        &self,
        env: &mut JNIEnv,
        reads: &[CorrectedRead],
        reference: &Rc<[u8]>,
        mut finish: impl FnMut(&mut JNIEnv, ReadThreadingGraph) -> HtsResult<Option<T>>,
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
        finish: &mut impl FnMut(&mut JNIEnv, ReadThreadingGraph) -> HtsResult<Option<T>>,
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
        Ok(finish(env, graph)?.map(GraphAttempt::Assembled))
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
        mut aligner: Option<&mut crate::smith_waterman_aligner::SmithWatermanAligner>,
        finish: &mut impl FnMut(&mut JNIEnv, &mut ReadThreadingGraph) -> HtsResult<T>,
    ) -> HtsResult<T> {
        if !self.pruneBeforeCycleCounting {
            self.chainPruner.pruneLowWeightChains(env, graph)?;
        }
        if self.recoverDanglingBranches {
            graph.recoverDanglingTailsWithAligner(
                env,
                self.pruneFactor,
                self.minDanglingBranchLength,
                self.recoverAllDanglingBranches,
                self.minMatchingBasesToDanglingEndRecovery,
                |env, r, a, p, s| {
                    crate::smith_waterman_aligner::alignAssembly(env, aligner.as_deref_mut(), r, a, p, s)
                },
                self.danglingEndSWParameters,
            )?;
            graph.recoverDanglingHeadsWithAligner(
                env,
                self.pruneFactor,
                self.minDanglingBranchLength,
                self.recoverAllDanglingBranches,
                self.minMatchingBasesToDanglingEndRecovery,
                |env, r, a, p, s| {
                    crate::smith_waterman_aligner::alignAssembly(env, aligner.as_deref_mut(), r, a, p, s)
                },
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

fn illegalState(message: impl fmt::Display) -> crate::reference_types::Failure {
    crate::reference_types::Failure(3, format!("java.lang.IllegalStateException: {message}"))
}
fn referenceLength(cigar: &[CigarElement]) -> i32 {
    cigar
        .iter()
        .filter(|e| e.consumes_reference_bases)
        .map(|e| e.length)
        .sum()
}
fn pathIsTooDivergentFromReference(cigar: &[CigarElement]) -> bool {
    cigar.iter().any(|e| e.operator == b'N')
}

impl ReadThreadingAssembler {
    pub fn sanityCheckReferenceGraph(graph: &SeqGraph, reference: &Haplotype) -> HtsResult<()> {
        let source = graph.getReferenceSourceVertex().ok_or_else(|| {
            illegalState("All reference graphs must have a reference source vertex.")
        })?;
        let sink = graph.getReferenceSinkVertex().ok_or_else(|| {
            illegalState("All reference graphs must have a reference sink vertex.")
        })?;
        let bases = graph
            .getReferenceBytes(source, sink, true, true)
            .unwrap_or_default();
        if bases != reference.getBases() {
            return Err(illegalState(format!("Mismatch between the reference haplotype and the reference assembly graph path. for graph BaseGraph{{kmerSize={}}} graph = {} haplotype = {}",graph.getKmerSize(),String::from_utf8_lossy(&bases),String::from_utf8_lossy(reference.getBases()))));
        }
        Ok(())
    }

    /// Ordinary sequence graphs, in assembly order. The argument is the
    /// non-reference subset that passed sanityCheckReferenceGraph. All results
    /// must see the same accumulating insertion-ordered set, even on later graphs.
    pub fn findBestPaths(
        &self,
        env: &mut JNIEnv,
        graphAsms: &[Rc<AssemblyResult>],
        refHaplotype: &SharedHaplotype,
        activeRegionWindow: &SimpleInterval,
        resultSet: Option<&mut AssemblyResultSet>,
        haplotypeToReferenceSWParameters: Parameters,
    ) -> HtsResult<Vec<SharedHaplotype>> {
        self.findBestPathsWithAligner(env, graphAsms, refHaplotype, activeRegionWindow, resultSet, haplotypeToReferenceSWParameters, None)
    }

    #[allow(clippy::too_many_arguments)]
    fn findBestPathsWithAligner(
        &self,
        env: &mut JNIEnv,
        graphAsms: &[Rc<AssemblyResult>],
        refHaplotype: &SharedHaplotype,
        activeRegionWindow: &SimpleInterval,
        mut resultSet: Option<&mut AssemblyResultSet>,
        haplotypeToReferenceSWParameters: Parameters,
        mut aligner: Option<&mut crate::smith_waterman_aligner::SmithWatermanAligner>,
    ) -> HtsResult<Vec<SharedHaplotype>> {
        use crate::graph_based_k_best_haplotype_finder::GraphBasedKBestHaplotypeFinder;
        use std::cell::RefCell;
        const MIN_HAPLOTYPE_REFERENCE_LENGTH: i32 = 30;
        let shared: SharedHaplotypes = Rc::new(RefCell::new(vec![]));
        let activeRegionStart = refHaplotype.borrow().getAlignmentStartHapwrtRef();
        for assemblyResult in graphAsms {
            let graph = assemblyResult
                .getSeqGraph()
                .ok_or_else(|| invalid("missing sequence graph"))?;
            let source = graph.getReferenceSourceVertex();
            let sink = graph.getReferenceSinkVertex();
            let (Some(source), Some(sink)) = (source, sink) else {
                let describe = |id: Option<usize>| {
                    id.map_or_else(|| "null".into(), |i| graph.vertexSet()[i].to_string())
                };
                return Err(invalid(format!("Both source and sink cannot be null but got {} and sink {} for graph BaseGraph{{kmerSize={}}}",describe(source),describe(sink),graph.getKmerSize())));
            };
            let finder = GraphBasedKBestHaplotypeFinder::new(env, graph, source, sink)?;
            let mut ordered = shared.borrow_mut();
            for path in finder.findBestHaplotypes(env, self.numBestHaplotypesPerGraph)? {
                let mut h = path.haplotype(env)?;
                h.setKmerSize(path.getGraph().getKmerSize());
                if ordered.iter().any(|old| old.borrow().equals(&h)) {
                    continue;
                }
                if path.isReference() {
                    refHaplotype.borrow_mut().setScore(path.score())
                }
                let reference = refHaplotype.borrow();
                let mut align = |strategy| {
                    calculateCigarWithAligner(reference.getBases(), h.getBases(), |r, a| {
                        crate::smith_waterman_aligner::alignAssembly(
                            env, aligner.as_deref_mut(), r, a, haplotypeToReferenceSWParameters, strategy,
                        )
                    })
                };
                let Some(cigar) = align(OverhangStrategy::SoftClip)? else {
                    continue;
                };
                let length = referenceLength(&cigar);
                if !cigar.is_empty()
                    && (pathIsTooDivergentFromReference(&cigar)
                        || length < MIN_HAPLOTYPE_REFERENCE_LENGTH)
                {
                    continue;
                }
                let expected = referenceLength(
                    reference
                        .getCigar()
                        .ok_or_else(|| illegalState("missing reference cigar"))?,
                );
                if cigar.is_empty() || length != expected {
                    let mut detail = String::new();
                    if !cigar.is_empty() {
                        if align(OverhangStrategy::Indel)?
                            .is_some_and(|retry| referenceLength(&retry) == expected)
                        {
                            continue;
                        }
                        detail = format!(
                            " ref = {} path {}",
                            reference.toString(env)?,
                            String::from_utf8_lossy(h.getBases())
                        );
                    }
                    let text = if cigar.is_empty() {
                        "*".into()
                    } else {
                        cigar
                            .iter()
                            .map(|e| format!("{}{}", e.length, e.operator as char))
                            .collect::<String>()
                    };
                    return Err(illegalState(format!("Smith-Waterman alignment failure. Cigar = {text} with reference length {length} but expecting reference length of {expected}{detail}")));
                }
                h.setCigar(&cigar)?;
                h.setAlignmentStartHapwrtRef(activeRegionStart);
                h.setGenomeLocation(activeRegionWindow.clone());
                let h = Rc::new(RefCell::new(h));
                ordered.push(h.clone());
                if let Some(set) = resultSet.as_deref_mut() {
                    set.add(h)?;
                }
            }
            let tmpRefHaplotype = Haplotype::new(env, refHaplotype.borrow().getBases(), false)?;
            if !ordered.is_empty() {
                if let Some(i) = ordered
                    .iter()
                    .position(|h| h.borrow().equals(&tmpRefHaplotype))
                {
                    ordered.remove(i);
                }
                if !ordered
                    .iter()
                    .any(|h| h.borrow().equals(&refHaplotype.borrow()))
                {
                    ordered.push(refHaplotype.clone());
                }
                if let Some(set) = resultSet.as_deref_mut() {
                    set.replaceAllHaplotypes(&ordered)?;
                }
            }
            assemblyResult.setDiscoveredHaplotypes(Some(shared.clone()));
        }
        let result = shared.borrow().clone();
        Ok(result)
    }
}

impl ReadThreadingAssembler {
    /// Region-returning runLocalAssembly overload for ordinary sequence graphs.
    /// The owned projection enters hard clipping while the finalized region and
    /// annotation pileup remain available to downstream genotyping.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn runLocalAssemblyForRegion(
        &self,
        env: &mut JNIEnv,
        prepared: (
            Rc<crate::assembly_region::AssemblyRegion>,
            Option<Vec<AssemblyRead>>,
        ),
        corrector: Option<crate::nearby_kmer_error_corrector::NearbyKmerErrorCorrector>,
        mut refHaplotype: Haplotype,
        fullReferenceWithPadding: Rc<[u8]>,
        refLoc: SimpleInterval,
        haplotypeCollapsing: Option<
            crate::long_homopolymer_haplotype_collapsing_engine::LongHomopolymerHaplotypeCollapsingEngine,
        >,
        haplotypeToReferenceSWParameters: Parameters,
        aligner: Option<&mut crate::smith_waterman_aligner::SmithWatermanAligner>,
    ) -> HtsResult<AssemblyResultSet> {
        if fullReferenceWithPadding.len() != refLoc.size() as usize {
            return Err(invalid(
                "Reference bases and reference loc must be the same size.",
            ));
        }
        if self.pruneFactor < 0 {
            return Err(invalid("Pruning factor cannot be negative"));
        }
        let (region, projection) = prepared;
        // As in runLocalAssembly, correct copies before hard clipping and retain
        // the finalized reads in the region for genotyping.
        let reads = if let Some(mut nearby) = corrector {
            nearby.correctReadsForAssembly(env, &region, projection)?
        } else if self.pileupErrorCorrectionLogOdds == f64::NEG_INFINITY {
            match projection {
                Some(reads) => reads,
                None => crate::assembly_based_caller_utils::finalizedReads(env, &region)?,
            }
        } else {
            crate::pileup_read_error_corrector::PileupReadErrorCorrector::new(
                self.pileupErrorCorrectionLogOdds,
                region.getHeader(),
            )
            .correctReadsForAssembly(env, &region, projection)?
        };
        let mut result = AssemblyResultSet::new();
        result.setRegionForGenotyping(region.clone());
        result.setFullReferenceWithPadding(fullReferenceWithPadding);
        result.setPaddedReferenceLoc(refLoc);
        result.setHaplotypeCollapsingEngine(haplotypeCollapsing);
        refHaplotype.setGenomeLocation(region.getPaddedSpan().clone());
        let reference = Rc::new(std::cell::RefCell::new(refHaplotype));
        result.add(reference.clone())?;
        self.assembleKmerGraphsAndHaplotypeCall(
            env,
            reads,
            &reference,
            region.getPaddedSpan(),
            &mut result,
            haplotypeToReferenceSWParameters,
            aligner,
        )?;
        Ok(result)
    }

    #[allow(clippy::too_many_arguments)]
    fn assembleKmerGraphsAndHaplotypeCall(
        &self,
        env: &mut JNIEnv,
        reads: Vec<AssemblyRead>,
        reference: &SharedHaplotype,
        window: &SimpleInterval,
        result: &mut AssemblyResultSet,
        parameters: Parameters,
        mut aligner: Option<&mut crate::smith_waterman_aligner::SmithWatermanAligner>,
    ) -> HtsResult<()> {
        let bases = Rc::from(reference.borrow().getBases());
        let mut nonRef = Vec::new();
        for graph in self.assembleSequenceGraphsWithAligner(
            env, reads, bases, aligner.as_deref_mut(),
        )? {
            if graph.getStatus() == Status::ASSEMBLED_SOME_VARIATION {
                let seq = graph
                    .getSeqGraph()
                    .ok_or_else(|| invalid("missing sequence graph"))?;
                Self::sanityCheckReferenceGraph(seq, &reference.borrow())?;
                nonRef.push(Rc::new(graph));
            }
        }
        self.findBestPathsWithAligner(env, &nonRef, reference, window, Some(result), parameters, aligner)?;
        Ok(())
    }
}

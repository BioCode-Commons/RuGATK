//! Read-threading graph preparation in ReadThreadingAssembler.createGraph.
//! Sequence-graph simplification and haplotype traversal follow this stage.
use super::{ChainPruner, ReadThreadingAssembler};
use crate::{
    abstract_read_threading_graph::SequenceForKmers,
    adaptive_chain_pruner::AdaptiveChainPruner,
    base_vertex::GraphContext,
    chain_pruner::ChainPruner as PruningAlgorithm,
    failure::{Failure, HtsResult},
    low_weight_chain_pruner::LowWeightChainPruner,
    queryname_sam::sam_error,
    read_threading_graph::ReadThreadingGraph,
    smith_waterman::{Parameters, Workspace},
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMTag};
use std::rc::Rc;

/// A failed assembly result (too few reference bases) and a discarded
/// attempt (null in Java) affect k-mer expansion differently.
enum GraphAttempt {
    Failed,
    Discarded,
    Cleaned(Box<ReadThreadingGraph>),
}

impl ReadThreadingAssembler {
    /// Only the read-threading part of createGraph. A cleaned graph is
    /// still subject to sequence-graph simplification and path discovery.
    #[allow(clippy::too_many_arguments)]
    fn createReadThreadingGraph<'a>(
        &self,
        context: &mut GraphContext,
        reads: impl IntoIterator<Item = &'a SAMRecord>,
        refBases: &[u8],
        kmerSize: i32,
        allowLowComplexityGraphs: bool,
        allowNonUniqueKmersInRef: bool,
        header: &SAMFileHeader,
        danglingEndSWParameters: Parameters,
    ) -> HtsResult<GraphAttempt> {
        if (refBases.len() as i64) < i64::from(kmerSize) {
            return Ok(GraphAttempt::Failed);
        }
        if self.debugGraphTransformations {
            return Err(Failure(
                3,
                "Read-threading graph debug output is unavailable".into(),
            ));
        }
        let reference: Rc<[u8]> = Rc::from(refBases);
        if !allowNonUniqueKmersInRef {
            let seq = SequenceForKmers::new(
                "ref".into(),
                reference.clone(),
                0,
                reference.len() as i32,
                1,
                true,
            )?;
            if !ReadThreadingGraph::determineNonUniqueKmers(&seq, kmerSize)?.is_empty() {
                return Ok(GraphAttempt::Discarded);
            }
        }
        let mut graph = ReadThreadingGraph::withOptions(
            context,
            kmerSize,
            self.minBaseQualityToUseInAssembly,
            self.numPruningSamples,
        )?;
        graph.linked = !self.generateSeqGraph;
        graph.setThreadingStartOnlyAtExistingVertex(!self.recoverDanglingBranches);
        graph.addSequence("ref".into(), reference, 1, true)?;
        for read in reads {
            let bases = read
                .tryGetReadBases()
                .map_err(sam_error)?
                .unwrap_or_default();
            let qualities = read
                .tryGetBaseQualities()
                .map_err(sam_error)?
                .unwrap_or_default();
            // Java asks for a sample only if a usable segment reaches k.
            graph.addReadWithSample(
                read.getReadName().unwrap_or("null"),
                || {
                    let group = read
                        .getStringAttribute(SAMTag::RG)
                        .map_err(|e| sam_error(e.into()))?;
                    Ok(group
                        .and_then(|id| header.getReadGroup(id))
                        .and_then(|rg| rg.getSample()))
                },
                Rc::from(bases),
                qualities,
            )?;
        }
        graph.buildGraphIfNecessary(context)?;
        let (fixed, adaptive);
        let pruner: &dyn PruningAlgorithm = match self.chainPruner {
            ChainPruner::LowWeight { pruneFactor } => {
                fixed = LowWeightChainPruner::new(pruneFactor)?;
                &fixed
            }
            ChainPruner::Adaptive {
                initialErrorProbability,
                logOddsThreshold,
                seedingLogOddsThreshold,
                maxUnprunedVariants,
            } => {
                adaptive = AdaptiveChainPruner::new(
                    initialErrorProbability,
                    logOddsThreshold,
                    seedingLogOddsThreshold,
                    maxUnprunedVariants,
                )?;
                &adaptive
            }
        };
        if self.pruneBeforeCycleCounting {
            pruner.pruneLowWeightChains(context, &mut graph)?;
        }
        if (self.generateSeqGraph && graph.hasCycles(context)?)
            || (!allowLowComplexityGraphs && graph.isLowQualityGraph())
        {
            return Ok(GraphAttempt::Discarded);
        }
        if !self.pruneBeforeCycleCounting {
            pruner.pruneLowWeightChains(context, &mut graph)?;
        }
        if self.recoverDanglingBranches {
            let mut workspace = Workspace::new(self.smithWatermanImplementation);
            graph.recoverDanglingTails(
                context,
                self.pruneFactor,
                self.minDanglingBranchLength,
                self.recoverAllDanglingBranches,
                self.minMatchingBasesToDanglingEndRecovery,
                |r, a, p, s| workspace.align(r, a, p, s),
                danglingEndSWParameters,
            )?;
            graph.recoverDanglingHeads(
                context,
                self.pruneFactor,
                self.minDanglingBranchLength,
                self.recoverAllDanglingBranches,
                self.minMatchingBasesToDanglingEndRecovery,
                |r, a, p, s| workspace.align(r, a, p, s),
                danglingEndSWParameters,
            )?;
        }
        if self.removePathsNotConnectedToRef {
            graph.removePathsNotConnectedToRef(context)?;
        }
        Ok(GraphAttempt::Cleaned(Box::new(graph)))
    }
}

use crate::{
    assembly_result::{AssemblyResult, Status},
    base_edge::BaseEdge,
    multi_sample_edge::MultiSampleEdge,
    seq_graph::SeqGraph,
    seq_vertex::SeqVertex,
};
impl ReadThreadingAssembler {
    #[allow(clippy::too_many_arguments)]
    pub fn createGraph<'a>(
        &self,
        context: &mut GraphContext,
        reads: impl IntoIterator<Item = &'a SAMRecord>,
        refBases: &[u8],
        kmerSize: i32,
        allowLowComplexityGraphs: bool,
        allowNonUniqueKmersInRef: bool,
        header: &SAMFileHeader,
        danglingEndSWParameters: Parameters,
    ) -> HtsResult<Option<AssemblyResult>> {
        let attempt = self.createReadThreadingGraph(
            context,
            reads,
            refBases,
            kmerSize,
            allowLowComplexityGraphs,
            allowNonUniqueKmersInRef,
            header,
            danglingEndSWParameters,
        )?;
        match attempt {
            GraphAttempt::Discarded => Ok(None),
            GraphAttempt::Failed => AssemblyResult::new(Status::FAILED, None, None).map(Some),
            GraphAttempt::Cleaned(graph) if !self.generateSeqGraph => {
                if self.recoverAllDanglingBranches && graph.hasCycles(context)? {
                    return Ok(None);
                }
                let status = if self.justReturnRawGraph
                    || graph.referencePath().is_some_and(|p| !p.is_empty())
                {
                    Status::ASSEMBLED_SOME_VARIATION
                } else {
                    Status::JUST_ASSEMBLED_REFERENCE
                };
                AssemblyResult::new(status, None, Some(*graph)).map(Some)
            }
            GraphAttempt::Cleaned(mut graph) => {
                let mut seq = graph.toSequenceGraph(context)?;
                let status = if self.justReturnRawGraph {
                    Status::ASSEMBLED_SOME_VARIATION
                } else {
                    seq.cleanNonRefPaths(context)?;
                    Self::cleanupSeqGraph(context, &mut seq)?
                };
                // The second cycle check is after sequence-graph cleanup in GATK.
                if self.recoverAllDanglingBranches && graph.hasCycles(context)? {
                    return Ok(None);
                }
                let threading = if self.justReturnRawGraph {
                    None
                } else {
                    Some(*graph)
                };
                AssemblyResult::new(status, Some(seq), threading).map(Some)
            }
        }
    }
    fn cleanupSeqGraph(context: &mut GraphContext, seqGraph: &mut SeqGraph) -> HtsResult<Status> {
        seqGraph.zipLinearChains(context)?;
        seqGraph.removeSingletonOrphanVertices(context)?;
        seqGraph.removeVerticesNotConnectedToRefRegardlessOfEdgeDirection(context)?;
        seqGraph.simplifyGraph(context)?;
        if seqGraph.getReferenceSourceVertex().is_none()
            || seqGraph.getReferenceSinkVertex().is_none()
        {
            return Ok(Status::JUST_ASSEMBLED_REFERENCE);
        }
        seqGraph.removePathsNotConnectedToRef(context)?;
        seqGraph.simplifyGraph(context)?;
        if seqGraph.vertexSet().len() == 1 {
            let dummy = SeqVertex::new(context, Rc::from(&b""[..]))?;
            let index = seqGraph.addVertex(context, dummy)?;
            let edge = MultiSampleEdge::fromBaseEdge(BaseEdge::new(true, 0)?);
            seqGraph.addEdge(context, 0, index, edge)?;
        }
        Ok(Status::ASSEMBLED_SOME_VARIATION)
    }
}

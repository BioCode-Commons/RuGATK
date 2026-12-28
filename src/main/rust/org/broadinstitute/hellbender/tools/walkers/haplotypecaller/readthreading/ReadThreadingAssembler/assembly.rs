//! ReadThreadingAssembler's sequence graph path for finalized regions.
use super::{DebugHistograms, LocalAssembly, ReadThreadingAssembler, ThreadingRead};
use crate::{
    assembly_based_caller_utils_native::{AssemblyReference, AssemblyRegionReads},
    assembly_result::{AssemblyResult, Status},
    base_vertex::GraphContext,
    cigar_utils::{calculateCigarWithAligner, CigarElement},
    failure::{Failure, HtsResult},
    graph_based_k_best_haplotype_finder::GraphBasedKBestHaplotypeFinder,
    haplotype_native::Haplotype,
    queryname_sam::exception,
    seq_graph::SeqGraph,
    smith_waterman::{OverhangStrategy, Parameters, Workspace},
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
const KMER_SIZE_ITERATION_INCREASE: i32 = 10;
const MAX_KMER_ITERATIONS_TO_ATTEMPT: i32 = 6;
const MIN_HAPLOTYPE_REFERENCE_LENGTH: i32 = 30;

fn illegal(message: impl Into<String>) -> Failure {
    exception("java.lang.IllegalStateException", message.into())
}
fn getReferenceLength(cigar: &[CigarElement]) -> i32 {
    cigar
        .iter()
        .filter(|e| e.consumes_reference_bases)
        .fold(0i32, |n, e| n.wrapping_add(e.length))
}
fn pathIsTooDivergentFromReference(cigar: &[CigarElement]) -> bool {
    cigar.iter().any(|e| e.operator == b'N')
}

fn sanityCheckGraph(graph: &SeqGraph, reference: &Haplotype) -> HtsResult<(usize, usize)> {
    let source = graph
        .getReferenceSourceVertex()
        .ok_or_else(|| illegal("All reference graphs must have a reference source vertex."))?;
    let sink = graph
        .getReferenceSinkVertex()
        .ok_or_else(|| illegal("All reference graphs must have a reference sink vertex."))?;
    if graph.getReferenceBytes(source, sink, true, true).as_deref() != Some(reference.getBases()) {
        return Err(illegal(
            "Mismatch between the reference haplotype and the reference assembly graph path.",
        ));
    }
    Ok((source, sink))
}

impl ReadThreadingAssembler {
    /// Sequence graphs with fixed chain pruning, without read correction or
    /// homopolymer collapsing. The input reads belong to the finalized region.
    pub fn runLocalAssembly<'a, 'span>(
        &self,
        context: &mut GraphContext,
        assemblyRegion: &'a AssemblyRegionReads<'span>,
        reference: AssemblyReference,
        header: &SAMFileHeader,
        danglingEndSWParameters: Parameters,
        haplotypeToReferenceSWParameters: Parameters,
    ) -> HtsResult<LocalAssembly<'a, 'span>> {
        let mut prepared = self.prepareLocalAssembly(assemblyRegion, reference)?;
        if !self.generateSeqGraph
            || self.debugGraphTransformations
            || self.graphOutputPath.is_some()
        {
            return Err(Failure(
                3,
                "Local assembly requires sequence graphs without debug outputs".into(),
            ));
        }
        self.assembleKmerGraphsAndHaplotypeCall(
            context,
            &prepared.correctedReads,
            &mut prepared.resultSet,
            header,
            danglingEndSWParameters,
            haplotypeToReferenceSWParameters,
        )?;
        Ok(prepared.resultSet)
    }

    fn assemble(
        &self,
        context: &mut GraphContext,
        reads: &[ThreadingRead<'_>],
        refHaplotype: &Haplotype,
        header: &SAMFileHeader,
        danglingEndSWParameters: Parameters,
    ) -> HtsResult<Vec<AssemblyResult>> {
        let mut results = Vec::with_capacity(self.kmerSizes.len());
        let mut create = |k, low, nonUnique| {
            self.createGraph(
                context,
                reads.iter().map(|r| &**r),
                refHaplotype.getBases(),
                k,
                low,
                nonUnique,
                header,
                danglingEndSWParameters,
            )
        };
        // A null result is discarded, a failed graph is retained and stops expansion.
        for &k in &self.kmerSizes {
            results.extend(create(
                k,
                self.dontIncreaseKmerSizesForCycles,
                self.allowNonUniqueKmersInRef,
            )?);
        }
        if results.is_empty() && !self.dontIncreaseKmerSizesForCycles {
            let mut k = *self.kmerSizes.iter().max().ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "array cannot be empty",
                )
            })?;
            for step in 1..=MAX_KMER_ITERATIONS_TO_ATTEMPT {
                k = k.wrapping_add(KMER_SIZE_ITERATION_INCREASE);
                let last = step == MAX_KMER_ITERATIONS_TO_ATTEMPT;
                if let Some(result) = create(k, last, last)? {
                    results.push(result);
                    break;
                }
            }
        }
        Ok(results)
    }

    fn assembleKmerGraphsAndHaplotypeCall(
        &self,
        context: &mut GraphContext,
        reads: &[ThreadingRead<'_>],
        set: &mut LocalAssembly<'_, '_>,
        header: &SAMFileHeader,
        dangling: Parameters,
        parameters: Parameters,
    ) -> HtsResult<()> {
        let results = self.assemble(
            context,
            reads,
            set.getReferenceHaplotype(),
            header,
            dangling,
        )?;
        // Dispatch once per region. Without debug output the empty visitor
        // needs no counters, allocations, locks, or per-graph option check.
        if let Some(output) = &self.debugOutput {
            let graphs = {
                let mut hist = output.lock().unwrap_or_else(|e| e.into_inner());
                Self::checkedGraphs(&results, set.getReferenceHaplotype(), |graph| {
                    DebugHistograms::add(&mut hist.kmersUsedHistogram, graph.getKmerSize());
                })?
            };
            self.findBestPaths(context, &graphs, set, parameters)?;
            let mut hist = output.lock().unwrap_or_else(|e| e.into_inner());
            DebugHistograms::add(&mut hist.haplotypeHistogram, set.getHaplotypeCount() as i32);
            Ok(())
        } else {
            let graphs = Self::checkedGraphs(&results, set.getReferenceHaplotype(), |_| {})?;
            self.findBestPaths(context, &graphs, set, parameters)
        }
    }

    #[inline]
    fn checkedGraphs<'g>(
        results: &'g [AssemblyResult],
        reference: &Haplotype,
        mut record: impl FnMut(&SeqGraph),
    ) -> HtsResult<Vec<(&'g SeqGraph, usize, usize)>> {
        let mut graphs = Vec::new();
        for result in results {
            if result.getStatus() == Status::ASSEMBLED_SOME_VARIATION {
                let g = result
                    .getSeqGraph()
                    .ok_or_else(|| illegal("Missing assembled sequence graph"))?;
                let (source, sink) = sanityCheckGraph(g, reference)?;
                graphs.push((g, source, sink));
                record(g);
            }
        }
        Ok(graphs)
    }

    fn findBestPaths(
        &self,
        context: &mut GraphContext,
        graphs: &[(&SeqGraph, usize, usize)],
        set: &mut LocalAssembly<'_, '_>,
        params: Parameters,
    ) -> HtsResult<()> {
        if graphs.is_empty() {
            return Ok(());
        }
        let mut reference = set
            .haplotypes
            .pop()
            .ok_or_else(|| illegal("Missing reference haplotype"))?;
        let activeStart = reference.getAlignmentStartHapwrtRef();
        let expected = getReferenceLength(
            reference
                .getCigar()
                .ok_or_else(|| illegal("Missing reference CIGAR"))?,
        );
        let mut ws = Workspace::new(self.smithWatermanImplementation);
        let mut paths = Vec::<Haplotype>::new();
        // All local assembly results in this branch are temporary. Carry
        // one insertion-ordered set across graphs and materialize the final
        // list only once. Keep the original reference's position on later
        // graphs, even when the reference-like nonreference path reappears.
        let mut refIndex = None;
        for &(graph, source, sink) in graphs {
            let finder = GraphBasedKBestHaplotypeFinder::new(context, graph, source, sink)?;
            for path in finder.findBestHaplotypes(context, self.numBestHaplotypesPerGraph)? {
                let mut h = path.haplotype()?;
                h.setKmerSize(graph.getKmerSize());
                if paths.contains(&h) || (refIndex.is_some() && h == reference) {
                    continue;
                }
                if path.isReference() {
                    reference.setScore(path.score());
                }
                let mut calculate = |strategy| {
                    calculateCigarWithAligner(reference.getBases(), h.getBases(), |r, a| {
                        ws.align(r, a, params, strategy).map_err(|message| {
                            exception("java.lang.IllegalArgumentException", message)
                        })
                    })
                };
                let Some(cigar) = calculate(OverhangStrategy::SoftClip)? else {
                    continue;
                };
                if cigar.is_empty() {
                    return Err(illegal(format!("Smith-Waterman alignment failure. Cigar = * with reference length 0 but expecting reference length of {expected}")));
                }
                let length = getReferenceLength(&cigar);
                if pathIsTooDivergentFromReference(&cigar)
                    || length < MIN_HAPLOTYPE_REFERENCE_LENGTH
                {
                    continue;
                }
                if length != expected {
                    let check = calculate(OverhangStrategy::Indel)?.ok_or_else(|| {
                        exception(
                            "java.lang.NullPointerException",
                            "Missing CIGAR using indel strategy",
                        )
                    })?;
                    if getReferenceLength(&check) == expected {
                        continue;
                    }
                    let text: String = cigar
                        .iter()
                        .map(|e| format!("{}{}", e.length, e.operator as char))
                        .collect();
                    return Err(illegal(format!("Smith-Waterman alignment failure. Cigar = {text} with reference length {length} but expecting reference length of {expected} ref = {}* path {}",String::from_utf8_lossy(reference.getBases()),String::from_utf8_lossy(h.getBases()))));
                }
                h.setCigar(&cigar)?;
                h.setAlignmentStartHapwrtRef(activeStart);
                h.setGenomeLocation(set.regionForGenotyping.paddedSpan.clone());
                paths.push(h);
            }
            if !paths.is_empty() {
                paths.retain(|h| h.isReference() || h.getBases() != reference.getBases());
                refIndex.get_or_insert(paths.len());
            }
        }
        set.referenceIndex = refIndex.unwrap_or(0);
        paths.insert(set.referenceIndex, reference);
        set.haplotypes = paths;
        Ok(())
    }
}

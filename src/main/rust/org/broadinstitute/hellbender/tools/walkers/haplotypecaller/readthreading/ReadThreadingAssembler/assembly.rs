//! ReadThreadingAssembler's sequence and linked graph paths for finalized regions.
use super::{LocalAssembly, ReadThreadingAssembler, ThreadingRead};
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
use crate::{
    junction_tree_k_best_haplotype_finder::JunctionTreeKBestHaplotypeFinder as LinkedFinder,
    junction_tree_linked_de_bruijn_graph::JunctionTreeLinkedDeBruijnGraph as LinkedGraph,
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
    /// Backward-compatible entry without a read corrector. The input reads
    /// belong to the finalized region and remain the genotyping input.
    pub fn runLocalAssembly<'a, 'span>(
        &self,
        context: &mut GraphContext,
        assemblyRegion: &'a AssemblyRegionReads<'span>,
        reference: AssemblyReference,
        header: &SAMFileHeader,
        danglingEndSWParameters: Parameters,
        haplotypeToReferenceSWParameters: Parameters,
    ) -> HtsResult<LocalAssembly<'a, 'span>> {
        self.runLocalAssemblyWithCorrector(
            context,
            assemblyRegion,
            reference,
            None,
            header,
            danglingEndSWParameters,
            haplotypeToReferenceSWParameters,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn runLocalAssemblyWithCorrector<'a, 'span>(
        &self,
        context: &mut GraphContext,
        assemblyRegion: &'a AssemblyRegionReads<'span>,
        reference: AssemblyReference,
        corrector: Option<&mut dyn crate::read_error_corrector_native::ReadErrorCorrector>,
        header: &SAMFileHeader,
        danglingEndSWParameters: Parameters,
        haplotypeToReferenceSWParameters: Parameters,
    ) -> HtsResult<LocalAssembly<'a, 'span>> {
        let mut prepared =
            self.prepareLocalAssemblyWithCorrector(assemblyRegion, reference, corrector)?;
        if self.debugGraphTransformations {
            return Err(Failure(
                3,
                "Local assembly does not support graph debug outputs".into(),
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
        if let Some(stats) = &self.debugOutput {
            stats
                .haplotypeHistogram
                .borrow_mut()
                .add(prepared.resultSet.getHaplotypeCount() as f64)?;
        }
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
        if !self.generateSeqGraph {
            return self.assembleGraphsAndExpandKmersGivenHaplotypes(
                context, reads, set, header, dangling, parameters,
            );
        }
        let results = self.assemble(
            context,
            reads,
            set.getReferenceHaplotype(),
            header,
            dangling,
        )?;
        let mut graphs = Vec::new();
        for result in &results {
            if result.getStatus() == Status::ASSEMBLED_SOME_VARIATION {
                let g = result
                    .getSeqGraph()
                    .ok_or_else(|| illegal("Missing assembled sequence graph"))?;
                let (source, sink) = sanityCheckGraph(g, set.getReferenceHaplotype())?;
                graphs.push(SearchGraph::Sequence(g, source, sink));
                self.recordKmerSize(g.getKmerSize())?;
            }
        }
        self.findBestPaths(context, &graphs, set, parameters)?;
        self.printGraphs(&graphs)
    }

    fn findBestPaths(
        &self,
        context: &mut GraphContext,
        graphs: &[SearchGraph<'_>],
        set: &mut LocalAssembly<'_, '_>,
        params: Parameters,
    ) -> HtsResult<bool> {
        if graphs.is_empty() {
            return Ok(false);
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
        for graph in graphs {
            let (k, candidates) = match graph {
                SearchGraph::Sequence(g, source, sink) => {
                    let f = GraphBasedKBestHaplotypeFinder::new(context, g, *source, *sink)?;
                    let paths = f.findBestHaplotypes(context, self.numBestHaplotypesPerGraph)?;
                    (
                        g.getKmerSize(),
                        paths
                            .iter()
                            .map(|p| p.haplotype())
                            .collect::<HtsResult<Vec<_>>>()?,
                    )
                }
                SearchGraph::Linked(g) => {
                    let f = LinkedFinder::withEndpoints(
                        g,
                        vec![g
                            .getReferenceSourceVertex()
                            .ok_or_else(|| illegal("Missing linked source"))?],
                        vec![g
                            .getReferenceSinkVertex()
                            .ok_or_else(|| illegal("Missing linked sink"))?],
                        self.recoverHaplotypesFromEdgesNotCoveredInJunctionTrees,
                    )?;
                    let paths = f.findBestHaplotypes(context, self.numBestHaplotypesPerGraph)?;
                    (
                        g.getKmerSize(),
                        paths
                            .iter()
                            .map(|p| p.haplotype())
                            .collect::<HtsResult<Vec<_>>>()?,
                    )
                }
            };
            for mut h in candidates {
                h.setKmerSize(k);
                if paths.contains(&h) || (refIndex.is_some() && h == reference) {
                    continue;
                }
                if h.isReference() {
                    reference.setScore(h.getScore());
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
        set.referenceIndex = if self.generateSeqGraph {
            refIndex.unwrap_or(0)
        } else {
            0
        };
        paths.insert(set.referenceIndex, reference);
        set.haplotypes = paths;
        Ok(refIndex.is_some())
    }
}

enum SearchGraph<'g> {
    Sequence(&'g SeqGraph, usize, usize),
    Linked(&'g LinkedGraph),
}

impl ReadThreadingAssembler {
    fn getExpandedKmerList(&self) -> HtsResult<Vec<i32>> {
        let mut sizes = self.kmerSizes.clone();
        if !self.dontIncreaseKmerSizesForCycles {
            let mut k = *sizes.iter().max().ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "Array size cannot be 0!",
                )
            })?;
            for _ in 0..MAX_KMER_ITERATIONS_TO_ATTEMPT {
                k = k.wrapping_add(KMER_SIZE_ITERATION_INCREASE);
                sizes.push(k);
            }
        }
        Ok(sizes)
    }
    fn assembleGraphsAndExpandKmersGivenHaplotypes(
        &self,
        context: &mut GraphContext,
        reads: &[ThreadingRead<'_>],
        set: &mut LocalAssembly<'_, '_>,
        header: &SAMFileHeader,
        dangling: Parameters,
        parameters: Parameters,
    ) -> HtsResult<()> {
        let sizes = self.getExpandedKmerList()?;
        let mut outputGraphs = Vec::new();
        for (i, &k) in sizes.iter().enumerate() {
            let last = i + 1 == sizes.len();
            let Some(result) = self.createGraph(
                context,
                reads.iter().map(|r| &**r),
                set.getReferenceHaplotype().getBases(),
                k,
                last || self.dontIncreaseKmerSizesForCycles,
                last || self.allowNonUniqueKmersInRef,
                header,
                dangling,
            )?
            else {
                continue;
            };
            match result.getStatus() {
                Status::FAILED => continue,
                Status::JUST_ASSEMBLED_REFERENCE => break,
                Status::ASSEMBLED_SOME_VARIATION => {}
            }
            let mut g = LinkedGraph::fromThreadedGraph(
                result
                    .intoThreadingGraph()
                    .ok_or_else(|| illegal("Missing linked read-threading graph"))?,
            )?;
            let source = g
                .getReferenceSourceVertex()
                .ok_or_else(|| illegal("Missing reference source"))?;
            let sink = g
                .getReferenceSinkVertex()
                .ok_or_else(|| illegal("Missing reference sink"))?;
            if g.getReferenceBytes(source, sink, true, true)?
                != set.getReferenceHaplotype().getBases()
            {
                return Err(illegal("Mismatch between the reference haplotype and the reference assembly graph path."));
            }
            g.postProcessForHaplotypeFinding(context)?;
            self.recordKmerSize(g.getKmerSize())?;
            // In 4.7 the linked finder never invokes annotatePathBasedOnGraph,
            // so no returned candidate is marked as poorly recovered.
            let found = self.findBestPaths(context, &[SearchGraph::Linked(&g)], set, parameters)?;
            if self.graphOutputPath.is_some() {
                outputGraphs.push(g);
            }
            if found {
                break;
            }
        }
        self.printGraphs(
            &outputGraphs
                .iter()
                .map(SearchGraph::Linked)
                .collect::<Vec<_>>(),
        )
    }
}

impl ReadThreadingAssembler {
    fn printGraphs(&self, graphs: &[SearchGraph<'_>]) -> HtsResult<()> {
        use std::io::{self, Write};
        let Some(path) = &self.graphOutputPath else {
            return Ok(());
        };
        // GATK reopens the destination for every assembly, retaining the last.
        let write = || -> io::Result<()> {
            let mut out = io::BufWriter::new(std::fs::File::create(path)?);
            writeln!(out, "digraph assemblyGraphs {{")?;
            for (index, graph) in graphs.iter().enumerate() {
                match graph {
                    SearchGraph::Sequence(g, _, _) => {
                        g.printGraph(&mut out, self.pruneFactor, |v, source| {
                            Ok(format!(
                                "{} ({}) {}",
                                String::from_utf8_lossy(v.getAdditionalSequence(source)),
                                v.hashCode(),
                                v.getAdditionalInfo()
                            ))
                        })?
                    }
                    SearchGraph::Linked(g) => {
                        g.printGraph(&mut out, self.pruneFactor, |v, source| {
                            let seq = v.getAdditionalSequence(source).map_err(io::Error::other)?;
                            Ok(format!(
                                "{} ({}) {}",
                                String::from_utf8_lossy(seq),
                                v.hashCode(),
                                v.getAdditionalInfo()
                            ))
                        })?;
                        g.writeJunctionTrees(&mut out, index)?;
                    }
                }
            }
            writeln!(out, "}}")?;
            out.flush()
        };
        write().map_err(|e| {
            Failure(
                2,
                format!("Could not create output file {}: {e}", path.display()),
            )
        })
    }
}

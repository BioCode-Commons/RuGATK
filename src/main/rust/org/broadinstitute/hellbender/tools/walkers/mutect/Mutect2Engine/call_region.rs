//! Ordinary somatic calls from the same padded regions used for traversal.
//! Each run owns one assembler and likelihood engine. Reads in adjacent
//! windows share PCR quality corrections, but never clipped bases or BAM annotations.
use super::{
    callRegionToAssembly, computeAndRealignReadLikelihoods, emitReferenceConfidence,
    AssembledRegion, AssemblyOptions, AssemblyRegionReads, AssemblyRegionTrimmer, GraphContext,
    HtsResult, ReadThreadingAssembler, RegionPreparation, VariantContext,
};
use crate::{
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    assembly_based_caller_utils_native::createLikelihoodCalculationEngine,
    haplotype_caller_genotyping_engine_native::call_events::PreparedEventMaps,
    indexed_sample_list::IndexedSampleList,
    mutect2::{RegionContext, Traversal},
    mutect_read_threading_assembler_argument_collection::MutectReadThreadingAssemblerArgumentCollection,
    pairhmm_likelihood_calculation_engine::PCRErrorModel,
    pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    somatic_genotyping_engine::{SomaticGenotypingEngine, SomaticRegion},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::{collections::HashMap, rc::Rc};

pub struct Mutect2Engine {
    // Keep the original handle alive for identity, even for duplicate names.
    // Entries are replaced before each region is clipped, including inactive ones.
    overlap: HashMap<*const SAMRecord, (Rc<SAMRecord>, SAMRecord)>,
    pub(crate) bam: Option<
        crate::haplotype_bam_writer_native::HaplotypeBAMWriter<
            crate::sam_file_destination_native::SAMFileDestination,
        >,
    >,
    samples: IndexedSampleList,
    caller: AssemblyBasedCallerArgumentCollection,
    assembler: ReadThreadingAssembler,
    graphs: GraphContext,
    likelihood: super::flow::LikelihoodEngine,
    pub(crate) prefilter: Option<crate::allele_filtering::somatic::Options>,
    pub(crate) collapse: Option<(usize, bool)>,
    mismappingRate: i32,
    genotyper: SomaticGenotypingEngine,
    confidence: Option<crate::somatic_reference_confidence_model::SomaticReferenceConfidenceModel>,
    annotations: crate::variant_annotator_engine_native::reads::VariantAnnotatorEngine,
    datasets: Option<crate::permutect_dataset_engine::Datasets>,
}

impl Drop for Mutect2Engine {
    fn drop(&mut self) {
        let _ = self.closeBam();
    }
}
impl Mutect2Engine {
    pub(crate) fn setSmithWaterman(&mut self, sw: crate::smith_waterman::Implementation) {
        self.assembler.smithWatermanImplementation = sw;
        self.caller.smithWatermanImplementation = sw;
    }
    pub(crate) fn closeBam(&mut self) -> HtsResult<()> {
        match self.bam.take() {
            Some(mut output) => output.close(),
            None => Ok(()),
        }
    }
    pub fn new(input: &Traversal<'_>) -> HtsResult<Self> {
        let hmm = createLikelihoodCalculationEngine(
            PCRErrorModel::CONSERVATIVE,
            "FASTEST_AVAILABLE",
            Default::default(),
            |v| internal(v),
        )?;
        Self::withLikelihoodEngine(
            input,
            super::flow::LikelihoodEngine::Pair(Box::new(hmm)),
            45,
            Default::default(),
        )
    }
    pub(crate) fn closeResults(&mut self) -> HtsResult<()> {
        let closed = self.datasets.take().map_or(Ok(()), |d| d.close());
        match &mut self.likelihood {
            super::flow::LikelihoodEngine::Pair(hmm) => hmm.closeResults().and(closed),
            super::flow::LikelihoodEngine::Flow(_) => closed,
        }
    }
    pub(crate) fn withLikelihoodEngine(
        input: &Traversal<'_>,
        likelihood: super::flow::LikelihoodEngine,
        mismappingRate: i32,
        options: (
            MutectReadThreadingAssemblerArgumentCollection,
            AssemblyBasedCallerArgumentCollection,
        ),
    ) -> HtsResult<Self> {
        let names = input
            .sampleNames
            .iter()
            .map(|s| Some(s.encode_utf16().collect::<Vec<_>>().into()))
            .collect::<Vec<_>>();
        let samples = IndexedSampleList::fromArray(Some(&names))
            .map_err(crate::genotyping_data::sampleError)?;
        let (config, mut caller) = options;
        caller.assemblerArgs.assemblerArgs = config.assemblerArgs.clone();
        let mut assembler = config.makeReadThreadingAssembler(|m| eprintln!("{m}"))?;
        assembler.minBaseQualityToUseInAssembly = caller.minBaseQualityScore;
        Ok(Self {
            overlap: HashMap::new(),
            bam: None,
            samples,
            caller,
            assembler,
            graphs: GraphContext::default(),
            prefilter: None,
            collapse: None,
            annotations: Default::default(),
            datasets: crate::permutect_dataset_engine::Datasets::open(input)?,
            likelihood,
            mismappingRate,
            genotyper: SomaticGenotypingEngine::new(input.mtac.minAF),
            confidence: if emitReferenceConfidence(input.mtac) {
                Some(crate::somatic_reference_confidence_model::SomaticReferenceConfidenceModel::new(input.sampleNames.len(),0,input.mtac.minAF)?)
            } else {
                None
            },
        })
    }

    pub fn callRegion(
        &mut self,
        input: &Traversal<'_>,
        ctx: &mut RegionContext<'_>,
        active: bool,
    ) -> HtsResult<Vec<VariantContext>> {
        let mt = input.mtac;
        if self.confidence.is_some() && input.sampleNames.len() != 1 {
            return Err(crate::queryname_sam::exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "readLikelihoods must contain exactly one sample but it contained {}",
                    input.sampleNames.len()
                ),
            ));
        }
        let view = ctx.getAssemblyRegion();
        let span = view.getSpan().clone();
        let padded = view.getPaddedSpan().clone();
        let original = view.getReads().to_vec();
        let mut region = AssemblyRegionReads {
            paddedSpan: &padded,
            reads: view
                .getReads()
                .iter()
                .map(|read| {
                    self.overlap
                        .remove(&Rc::as_ptr(read))
                        .map_or_else(|| read.as_ref().clone(), |(_, adjusted)| adjusted)
                })
                .collect(),
            hardClippedPileupReads: vec![],
            finalized: false,
        };
        let prep = RegionPreparation {
            span: &span,
            isActive: active,
            readsHeader: input.header,
            sampleNameToUse: None,
            justDetermineActiveRegions: false,
            forceCallFiltered: input.forceCallFiltered,
        };
        let dict = input.header.getSequenceDictionary();
        let trimmer = AssemblyRegionTrimmer::new(input.regionArgs, Some(dict))?;
        let pileup = Default::default();
        let distance = mt.getDefaultMaxMnpDistance();
        let opts = AssemblyOptions {
            caller: &self.caller,
            pileupDetectionArgs: &pileup,
            maxMnpDistance: distance,
            mappingQualityThreshold: 20,
            keepRG: None,
            doNotCorrectOverlappingBaseQualities: true,
            dontGenotype: false,
            disableOptimizations: false,
        };
        let given = if active && !region.reads.is_empty() {
            match ctx.getFeatureContext().features {
                Some(features) => features.givenAlleles(&padded)?,
                None => vec![],
            }
        } else {
            vec![]
        };
        let reference = ctx
            .getReferenceContext()
            .reference
            .ok_or_else(|| internal("Missing reference for somatic assembly"))?;
        let assembled = callRegionToAssembly(
            &prep,
            &mut region,
            &self.samples,
            mt,
            &opts,
            reference,
            &padded,
            &self.assembler,
            &trimmer,
            &mut self.graphs,
            |adjusted| {
                self.overlap.clear();
                for (source, read) in original.into_iter().zip(adjusted) {
                    // FragmentUtils always sets both indel tags on corrected mates.
                    if read.getReadPairedFlag()
                        && read
                            .hasAttribute("BI")
                            .map_err(|e| crate::queryname_sam::exception(e.className(), e))?
                    {
                        self.overlap
                            .insert(Rc::as_ptr(&source), (source, read.clone()));
                    }
                }
                Ok(())
            },
            || Ok(given),
            || Ok((vec![], vec![])),
            |msg| eprintln!("{msg}"),
        )?;
        let mut g = match assembled {
            AssembledRegion::NoCalls => return Ok(Vec::new()),
            AssembledRegion::Genotype(g) => g,
            AssembledRegion::ReferenceModelForNoVariation { .. } => {
                let Some(model) = &mut self.confidence else {
                    return Ok(Vec::new());
                };
                let sample = input.sampleNames[0];
                return model.referenceModelForNoVariation(
                    sample,
                    input.header,
                    &span,
                    reference,
                    &mut region,
                );
            }
        };
        let mut ll = match &mut self.likelihood {
            super::flow::LikelihoodEngine::Flow(flow) => flow.compute(&mut g, &self.caller)?,
            super::flow::LikelihoodEngine::Pair(hmm) => {
                computeAndRealignReadLikelihoods(&mut g, hmm, &self.caller)?
            }
        };
        let originalList = g.assemblyResult.getHaplotypeList();
        let restored=match self.collapse {
            Some((hmerSizeThreshold,partialMode))=>crate::long_homopolymer_haplotype_collapsing_engine_native::LongHomopolymerHaplotypeCollapsingEngine{hmerSizeThreshold,partialMode,alignmentParameters:self.caller.getHaplotypeToReferenceSWParameters()}.restoreSomatic(originalList,&g.fullReferenceWithPadding,&g.paddedReferenceLoc,&g.originalPaddedSpan,&mut ll)?,
            None=>None,
        };
        let effective = restored.as_deref().unwrap_or(originalList);
        let maps = PreparedEventMaps::new(
            effective,
            &g.fullReferenceWithPadding,
            &g.paddedReferenceLoc,
            distance,
        )?;
        let originalHaps = maps.mapped();
        let selected;
        let haps = if let Some(options) = self.prefilter {
            selected = crate::allele_filtering::somatic::filterAlleles(
                &originalHaps,
                &mut ll,
                &self.genotyper,
                options,
                |s, i| g.reads[s][i].as_ref().getReadNegativeStrandFlag(),
            )?;
            &selected
        } else {
            &originalHaps
        };
        let (germline, panel) = match ctx.getFeatureContext().features {
            Some(f) => (f.germlineResource(&g.span)?, f.panelOfNormals(&g.span)?),
            None => (vec![], vec![]),
        };
        let contigLength = dict
            .getSequence(span.getContig())
            .ok_or_else(|| internal("Unknown assembly contig"))?
            .getSequenceLength();
        let site = SomaticRegion {
            sampleNames: input.sampleNames,
            activeRegionWindow: &g.span,
            contigLength,
            givenAlleles: &g.givenAlleles,
            germlineResource: &germline,
            panelOfNormals: &panel,
            informativeReadOverlapMargin: 2,
            phredScaledGlobalReadMismappingRate: self.mismappingRate,
        };
        let mut bamReads = if self.bam.is_some() {
            let mut copy = g
                .reads
                .iter()
                .map(|sample| {
                    sample
                        .iter()
                        .map(|r| r.as_ref().clone())
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let mut slices = copy.iter_mut().map(Vec::as_mut_slice).collect::<Vec<_>>();
            crate::assembly_based_caller_utils_native::annotateSelectedReadRegions(
                &haps.iter().map(|h| h.haplotype).collect::<Vec<_>>(),
                &ll,
                &mut slices,
                true,
                &g.span,
            )?;
            for (sample, tagged) in g.reads.iter_mut().zip(&copy) {
                for (r, t) in sample.iter_mut().zip(tagged) {
                    *r = std::borrow::Cow::Owned(t.clone());
                }
            }
            Some(copy)
        } else {
            None
        };
        let reads = g.reads.iter().map(Vec::as_slice).collect::<Vec<_>>();
        let truth = if self.datasets.is_some() {
            match ctx.getFeatureContext().features {
                Some(f) => f.datasetTruth(&g.span)?,
                None => [None, None],
            }
        } else {
            [None, None]
        };
        let reference = ctx
            .getReferenceContext()
            .reference
            .ok_or_else(|| internal("Missing reference for somatic annotation"))?;
        let calls = self.genotyper.callMutationsWithPosition(
            &haps,
            &mut ll,
            &reads,
            mt,
            &site,
            || crate::utils::getRandomGenerator().nextDouble(),
            |v, byRead, fragments, merged_start, groups, _| {
                if let Some(copy) = &mut bamReads {
                    tagFragments(&v, fragments, &g.reads, copy)?;
                }
                let v = self.annotations.annotateSomaticReads(
                    v,
                    input.sampleNames,
                    &reads,
                    byRead,
                    mt,
                )?;
                let v = if mt.usesAnnotation("TandemRepeat") {
                    crate::tandem_repeat_native::annotateWindow(
                        reference,
                        padded.getStart(),
                        padded.getEnd(),
                        v,
                    )?
                } else {
                    v
                };
                let annotated = crate::variant_annotator_engine_native::reads::annotateFragments(
                    v,
                    input.sampleNames,
                    fragments,
                    mt.usesAnnotation("FragmentDepthPerAlleleBySample"),
                    mt.usesAnnotation("OrientationBiasReadCounts"),
                )?;
                if let Some(datasets) = &mut self.datasets {
                    let bases = reference.getBases(
                        padded.getContig(),
                        padded.getStart(),
                        padded.getEnd(),
                    )?;
                    datasets.add(
                        input,
                        &annotated,
                        merged_start,
                        padded.getStart(),
                        bases.as_ref(),
                        &truth,
                        &haps,
                        groups,
                        byRead,
                        &reads,
                    )?;
                }
                Ok(annotated)
            },
            |m| eprintln!("{m}"),
        )?;
        let (calls, supporting) = calls.intoParts();
        if let (Some(writer), Some(copy)) = (&mut self.bam, bamReads) {
            let all = originalHaps.iter().map(|h| h.haplotype).collect::<Vec<_>>();
            let called = supporting.iter().map(|h| h.haplotype).collect::<Vec<_>>();
            let samples = copy.iter().map(Vec::as_slice).collect::<Vec<_>>();
            crate::haplotype_caller_engine_native::writeBamOutput(
                writer,
                &all,
                &g.paddedReferenceLoc,
                &called,
                g.assemblyResult.getReferenceHaplotype(),
                false,
                (&ll, &samples),
                &g.span,
            )?;
        }
        match &mut self.confidence {
            Some(model) => model.calledRegion(input.sampleNames[0], &g, reference, &ll, calls),
            None => Ok(calls),
        }
    }
}

// Associate each fragment with the original sample's read identities. Two
// records with the same name may not share an alignment or allele tag.
fn tagFragments(
    vc: &VariantContext,
    samples: &[crate::allele_likelihoods_native::MarginalizedEvidence<'_, '_>],
    records: &[Vec<std::borrow::Cow<'_, ruhtsjdk::htsjdk::samtools::SAMRecord>>],
    copies: &mut [Vec<ruhtsjdk::htsjdk::samtools::SAMRecord>],
) -> HtsResult<()> {
    use crate::{
        allele_likelihoods_native::bestAllelesBreakingTies,
        assembly_based_caller_utils_native::appendSupportedAllele,
        depth_per_allele_by_sample_native::AlleleDepths, likelihood_matrix::LikelihoodMatrix,
    };
    if samples.len() != records.len() || copies.len() != records.len() {
        return Err(internal("BAM sample count mismatch"));
    }
    let selection = AlleleDepths::new(vc, vc.getAlleles(), true);
    let rows = selection
        .subsetRows()?
        .ok_or_else(|| internal("Missing BAM allele mapping"))?;
    let mut labels = vec![None; rows.order.len()];
    for ((sample, source), copy) in samples.iter().zip(records).zip(copies) {
        if sample.rows().len() != rows.order.len() || source.len() != copy.len() {
            return Err(internal("Invalid fragment dimensions"));
        }
        let ids = source
            .iter()
            .enumerate()
            .map(|(i, r)| (std::ptr::from_ref(r.as_ref()), i))
            .collect::<std::collections::HashMap<_, _>>();
        let order = rows
            .order
            .iter()
            .map(|&(i, _)| sample.rows()[i].as_slice())
            .collect::<Vec<_>>();
        let matrix = LikelihoodMatrix::new(
            &order,
            i32::try_from(sample.evidence().len()).map_err(internal)?,
        )
        .map_err(internal)?;
        let best = bestAllelesBreakingTies(matrix, rows.reference, sample.isNaturalLog);
        for (fragment, b) in sample.evidence().iter().zip(best) {
            if !b.isInformative() {
                continue;
            }
            let slot = rows.order[b
                .allele
                .ok_or_else(|| internal("Missing informative allele"))?]
            .1;
            let label = labels[slot]
                .get_or_insert_with(|| format!("{}:{}={}", vc.getContig(), vc.getStart(), slot));
            for &read in fragment.getReads() {
                let i = *ids
                    .get(&std::ptr::from_ref(read))
                    .ok_or_else(|| internal("Fragment missing from original BAM evidence"))?;
                appendSupportedAllele(&mut copy[i], label)?;
            }
        }
    }
    Ok(())
}

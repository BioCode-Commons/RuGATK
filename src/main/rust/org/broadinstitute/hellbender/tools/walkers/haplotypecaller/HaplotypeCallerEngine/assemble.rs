//! Ordinary HaplotypeCallerEngine.callRegion after RegionPreparation and
//! through splitting the retained and filtered reads by sample.
use super::{no_variation::failsReadFilter, RegionDecision, RegionPreparation};
use crate::{
    alignment_utils::unclippedReadLength,
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    assembly_based_caller_utils_native::{
        assembleReads, splitRecordsBySample, AssemblyRegionReads, FinalizationOptions,
    },
    assembly_region::{ReadBackedAssemblyRegion, RegionAlignmentData},
    assembly_region_native::AssemblyRegion,
    assembly_region_trimmer_native::AssemblyRegionTrimmer,
    assembly_result_set_native::{
        allVariationEvents, GenotypingAssembly, HAPLOTYPE_DELETION_WARNING,
    },
    base_vertex::GraphContext,
    failure::{Failure, HtsResult},
    haplotype_event_native::Event,
    pileup_detection_argument_collection::PileupDetectionArgumentCollection,
    queryname_sam::sam_error,
    read_threading_assembler_native::ReadThreadingAssembler,
    reference_context_native::ReferenceContext,
    sample_list::SampleList,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{samtools::SAMRecord, variant::variantcontext::VariantContext};
use std::{borrow::Cow, collections::HashMap, rc::Rc};

pub struct AssemblyOptions<'a> {
    pub caller: &'a AssemblyBasedCallerArgumentCollection,
    pub pileupDetectionArgs: &'a PileupDetectionArgumentCollection,
    pub maxMnpDistance: i32,
    pub mappingQualityThreshold: i32,
    pub keepRG: Option<&'a str>,
    pub doNotCorrectOverlappingBaseQualities: bool,
    pub dontGenotype: bool,
    pub disableOptimizations: bool,
}

/// Assembly does not inspect the priors. Carry either the original owned
/// records or the borrowed supporting variants through this stage intact.
pub enum AssembledRegion<'a, P = Vec<VariantContext>> {
    NoCalls,
    ReferenceModelForNoVariation {
        VCpriors: P,
        needsFinalization: bool,
    },
    Genotype(Box<GenotypingInput<'a, P>>),
}

pub struct GenotypingInput<'a, P = Vec<VariantContext>> {
    pub VCpriors: P,
    /// The full force-calling list also feeds assignGenotypeLikelihoods.
    /// Injection may omit an already assembled or incompatible event.
    pub givenAlleles: Vec<Event>,
    /// The two non-variant flanks refer to the original finalized reads.
    /// Keep this borrow alongside the trimmed evidence so both can be
    /// used without converting borrowed realignment results to owned reads.
    pub originalReads: &'a [SAMRecord],
    pub assemblyResult: GenotypingAssembly,
    pub fullReferenceWithPadding: Vec<u8>,
    pub paddedReferenceLoc: SimpleInterval,
    pub span: SimpleInterval,
    pub paddedSpan: SimpleInterval,
    /// Both vectors follow samplesList, including empty entries.
    pub reads: Vec<Vec<Cow<'a, SAMRecord>>>,
    pub perSampleFilteredReadList: Vec<Vec<Cow<'a, SAMRecord>>>,
}

impl<P> GenotypingInput<'_, P> {
    /// The ordinary PairHMM branch of callRegion. Preserve the SAM records
    /// themselves: HMM_BASE_QUALITIES_TAG is a transient attribute on each
    /// original evidence object, including reads later disqualified.
    pub fn computeReadLikelihoods(
        &self,
        engine: &mut crate::pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    ) -> HtsResult<Vec<crate::allele_likelihoods_native::SampleEvidenceLikelihoods>> {
        let alleles: Vec<_> = self
            .assemblyResult
            .getHaplotypeList()
            .iter()
            .map(|h| h.asLikelihoodHaplotype())
            .collect();
        let reference = alleles.iter().position(|h| h.reference);
        let reads: Vec<_> = self.reads.iter().map(Vec::as_slice).collect();
        engine.computeReadLikelihoodsWithRecords(&alleles, reference, &reads, true)
    }

    /// Normal (non-stepwise, non-PD, no allele subsetting) callRegion path.
    /// Compute all replacements first, as changeEvidence does. Evidence IDs
    /// index the original sample order, so non-selected reads stay intact.
    pub fn realignReadsToTheirBestHaplotype(
        &mut self,
        readLikelihoods: &[crate::allele_likelihoods_native::SampleEvidenceLikelihoods],
        caller: &AssemblyBasedCallerArgumentCollection,
    ) -> HtsResult<()> {
        self.realignReadsToTheirBestHaplotypeWithAligner(
            readLikelihoods, caller, crate::smith_waterman::Implementation::default(),
        )
    }

    pub(crate) fn realignReadsToTheirBestHaplotypeWithAligner(
        &mut self,
        readLikelihoods: &[crate::allele_likelihoods_native::SampleEvidenceLikelihoods],
        caller: &AssemblyBasedCallerArgumentCollection,
        smithWatermanImplementation: crate::smith_waterman::Implementation,
    ) -> HtsResult<()> {
        self.realignReadsToTheirBestHaplotypeWithAliases(
            readLikelihoods, caller, smithWatermanImplementation, None,
        )
    }

    pub(crate) fn realignReadsToTheirBestHaplotypeWithAliases(
        &mut self,
        readLikelihoods: &[crate::allele_likelihoods_native::SampleEvidenceLikelihoods],
        caller: &AssemblyBasedCallerArgumentCollection,
        smithWatermanImplementation: crate::smith_waterman::Implementation,
        aliases: Option<&mut crate::allele_likelihoods_native::EvidenceAliases>,
    ) -> HtsResult<()> {
        let params = caller.getReadToHaplotypeSWParameters()?;
        let reads: Vec<_> = self.reads.iter().map(Vec::as_slice).collect();
        let replacements = crate::assembly_based_caller_utils_native::realignRecordsToTheirBestHaplotypeWithAligner(
            self.assemblyResult.getHaplotypeList(),
            readLikelihoods,
            &reads,
            false,
            self.assemblyResult.getReferenceHaplotype(),
            &self.paddedReferenceLoc,
            params,
            smithWatermanImplementation,
        )?;
        let mut records: Vec<_> = self.reads.iter_mut().map(Vec::as_mut_slice).collect();
        match aliases {
            None => crate::allele_likelihoods_native::changeEvidenceRecords(
                readLikelihoods, &mut records, replacements, Cow::Owned,
            ),
            Some(out) => crate::allele_likelihoods_native::changeEvidenceRecordsWithAliases(
                readLikelihoods, &mut records, replacements, Cow::Owned, Some(out),
            ),
        }
    }
}

const MINIMUM_READ_LENGTH_AFTER_TRIMMING: i32 = 10;

/// LinkedHashSet semantics for the rejected records. A hash collision
/// must not discard a distinct read. Records with equal SAM fields always
/// have the same outcome, so removal needs no second scan of the source.
fn filterNonPassingReads<'a>(
    input: Vec<Cow<'a, SAMRecord>>,
    preparation: &RegionPreparation<'_>,
    args: &AssemblyOptions<'_>,
) -> HtsResult<(Vec<Cow<'a, SAMRecord>>, Vec<Cow<'a, SAMRecord>>)> {
    let mut accepted = Vec::with_capacity(input.len());
    let mut rejected = Vec::<Cow<'a, SAMRecord>>::new();
    let mut positions = HashMap::<i32, Vec<usize>>::new();
    'record: for read in input {
        let length = unclippedReadLength(&read)?;
        // Stubs must not be returned as filtered genotyping evidence.
        if length < MINIMUM_READ_LENGTH_AFTER_TRIMMING {
            continue;
        }
        if failsReadFilter(
            &read,
            length,
            preparation.readsHeader,
            args.mappingQualityThreshold,
            args.keepRG,
        )? {
            let bucket = positions
                .entry(read.hashCode().map_err(sam_error)?)
                .or_default();
            for &pos in bucket.iter() {
                if read.equals(&rejected[pos]).map_err(sam_error)? {
                    continue 'record;
                }
            }
            bucket.push(rejected.len());
            rejected.push(read);
        } else {
            accepted.push(read);
        }
    }
    Ok((accepted, rejected))
}

/// The single-machine caller owns the finalized read tracks. Keep the
/// initial local genotyper's ploidy, including when later trimming removes
/// the only overlap with a custom ploidy interval.
pub struct PreparedStreamRegion<'a, 'v> {
    pub preparation: RegionPreparation<'a>,
    pub decision: RegionDecision<super::SupportingVariants<'v>>,
    pub region: AssemblyRegionReads<'a>,
    pub samplePloidy: i32,
    pub alignmentData: &'a [RegionAlignmentData],
}

fn requireOrdinaryAssembly(args: &AssemblyOptions<'_>) -> HtsResult<()> {
    if args.pileupDetectionArgs.generatePDHaplotypes
        || args.pileupDetectionArgs.debugPileupStdout
    {
        return Err(Failure(
            3,
            "This assembly path requires ordinary haplotypes without pileup debug output"
                .into(),
        ));
    }
    Ok(())
}

/// Use with AssemblyRegionWalker.processReadShard after forceActive.
/// None represents NO_CALLS. The reference-only and active arms use
/// different settings for the auxiliary hard-clipped read track.
#[allow(clippy::too_many_arguments)]
pub fn prepareStreamedRegion<'a, 'v>(
    source: &'a mut ReadBackedAssemblyRegion<Rc<SAMRecord>>,
    features: &'v mut super::HaplotypeCallerFeatures,
    samples: &impl SampleList,
    sampleNameToUse: Option<&'a str>,
    ploidyRegions: &super::PloidyRegions,
    init: &super::InitializationArguments,
    args: &AssemblyOptions<'_>,
    justDetermineActiveRegions: bool,
    forceCallFiltered: bool,
) -> HtsResult<Option<PreparedStreamRegion<'a, 'v>>> {
    let samplePloidy = ploidyRegions.samplePloidyForRegion(source.getSpan(), init.samplePloidy)?;
    if justDetermineActiveRegions {
        return Ok(None);
    }
    // Preparation filters the region's own handle list. The iterator has
    // already copied the handles needed by the next region, not their SAM
    // payloads. No input record is modified by sample selection.
    let mut reads = source.takeReads();
    let preparation = RegionPreparation {
        span: source.getSpan(),
        isActive: source.isActive(),
        readsHeader: source.getHeader(),
        sampleNameToUse,
        justDetermineActiveRegions,
        forceCallFiltered,
    };
    let decision = preparation.prepareCallRegionWithFeatures(
        &mut reads, source.getPaddedSpan(), features,
    )?;
    let trackHardclippedReads = match &decision {
        RegionDecision::NoCalls => return Ok(None),
        RegionDecision::ReferenceModelForNoVariation { .. } => {
            if !init.emitReferenceConfidence() {
                return Ok(None);
            }
            args.pileupDetectionArgs.usePileupDetection
        }
        RegionDecision::Assemble { .. } => {
            requireOrdinaryAssembly(args)?;
            true
        }
    };
    let finalization = FinalizationOptions::forCaller(
        args.caller, !args.doNotCorrectOverlappingBaseQualities, trackHardclippedReads,
    );
    let region = AssemblyRegionReads::finalizeSharedReads(
        source.getPaddedSpan(), reads, source.getHeader(), samples, &finalization,
    )?;
    Ok(Some(PreparedStreamRegion {
        preparation, decision, region, samplePloidy, alignmentData: source.getAlignmentData(),
    }))
}

impl<'span> RegionPreparation<'span> {
    /// Continue prepareCallRegion's decision without querying features
    /// twice. Pileup detection is lazy, in the same position as in the
    /// original method. The event vectors retain Java iteration order.
    /// The supplied logger handles the caller-wide one-shot warning.
    #[allow(clippy::too_many_arguments)]
    pub fn callRegionToAssembly<'r, P>(
        &self,
        decision: RegionDecision<P>,
        region: &'r mut AssemblyRegionReads<'_>,
        samplesList: &impl SampleList,
        args: &AssemblyOptions<'_>,
        referenceContext: &mut ReferenceContext,
        window: &SimpleInterval,
        engine: &ReadThreadingAssembler,
        trimmer: &AssemblyRegionTrimmer<'_>,
        graphs: &mut GraphContext,
        goodAndBadPileupEvents: impl FnOnce() -> HtsResult<(Vec<Event>, Vec<Event>)>,
        warnOnce: impl FnMut(&str),
    ) -> HtsResult<AssembledRegion<'r, P>>
    where
        'span: 'r,
    {
        self.callRegionToAssemblyWithDebug(
            decision, region, samplesList, args, referenceContext, window, engine, trimmer,
            graphs, goodAndBadPileupEvents, warnOnce, None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn callRegionToAssemblyWithDebug<'r, P>(
        &self,
        decision: RegionDecision<P>,
        region: &'r mut AssemblyRegionReads<'_>,
        samplesList: &impl SampleList,
        args: &AssemblyOptions<'_>,
        referenceContext: &mut ReferenceContext,
        window: &SimpleInterval,
        engine: &ReadThreadingAssembler,
        trimmer: &AssemblyRegionTrimmer<'_>,
        graphs: &mut GraphContext,
        goodAndBadPileupEvents: impl FnOnce() -> HtsResult<(Vec<Event>, Vec<Event>)>,
        warnOnce: impl FnMut(&str),
        assemblyDebugOutStream: Option<&mut super::AssemblyDebugOutStream>,
    ) -> HtsResult<AssembledRegion<'r, P>>
    where
        'span: 'r,
    {
        self.callRegionToAssemblyWithOutputs(
            decision, region, samplesList, args, referenceContext, window, engine, trimmer,
            graphs, goodAndBadPileupEvents, warnOnce, assemblyDebugOutStream, None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn callRegionToAssemblyWithOutputs<'r, P>(
        &self,
        decision: RegionDecision<P>,
        region: &'r mut AssemblyRegionReads<'_>,
        samplesList: &impl SampleList,
        args: &AssemblyOptions<'_>,
        referenceContext: &mut ReferenceContext,
        window: &SimpleInterval,
        engine: &ReadThreadingAssembler,
        trimmer: &AssemblyRegionTrimmer<'_>,
        graphs: &mut GraphContext,
        goodAndBadPileupEvents: impl FnOnce() -> HtsResult<(Vec<Event>, Vec<Event>)>,
        mut warnOnce: impl FnMut(&str),
        mut assemblyDebugOutStream: Option<&mut super::AssemblyDebugOutStream>,
        assembledEventMapVariants: Option<
            &mut crate::read_threading_assembler_native::AssembledEventMapVariants,
        >,
    ) -> HtsResult<AssembledRegion<'r, P>>
    where
        'span: 'r,
    {
        let (VCpriors, givenAlleles) = match decision {
            RegionDecision::NoCalls => return Ok(AssembledRegion::NoCalls),
            RegionDecision::ReferenceModelForNoVariation { VCpriors } => {
                return Ok(AssembledRegion::ReferenceModelForNoVariation {
                    VCpriors,
                    needsFinalization: true,
                })
            }
            RegionDecision::Assemble {
                VCpriors,
                givenAlleles,
            } => (VCpriors, givenAlleles),
        };
        requireOrdinaryAssembly(args)?;
        if let Some(stream) = assemblyDebugOutStream.as_deref_mut() {
            stream.beforeAssembly(self.span, &mut region.reads)?;
        }
        let mut untrimmed = assembleReads(
            region,
            args.caller,
            self.readsHeader,
            samplesList,
            referenceContext,
            engine,
            graphs,
            !args.doNotCorrectOverlappingBaseQualities,
            false,
        )?;
        if let Some(output) = assembledEventMapVariants {
            ReadThreadingAssembler::addAssembledVariantsToEventMapOutput(
                &mut untrimmed, output, args.maxMnpDistance,
            )?;
        }
        if let Some(stream) = assemblyDebugOutStream {
            stream.afterAssembly(untrimmed.getHaplotypeList())?;
        }
        let original = untrimmed.regionForGenotyping;
        let active = AssemblyRegion {
            activeSpan: self.span,
            paddedSpan: original.paddedSpan,
            isActive: self.isActive,
            header: self.readsHeader,
            reads: &original.reads,
        };
        let (good, bad) = goodAndBadPileupEvents()?;
        let bad = bad.into_iter().collect();
        let events = allVariationEvents(
            untrimmed.getVariationEvents(args.maxMnpDistance)?,
            &good,
            &bad,
            &givenAlleles,
        );
        let trim = trimmer.trim(&active, &events, referenceContext, window)?;
        if !trim.isVariationPresent() && !args.disableOptimizations {
            return Ok(AssembledRegion::ReferenceModelForNoVariation {
                VCpriors,
                needsFinalization: false,
            });
        }
        let region = trim.getVariantRegion()?;
        let sw = args.caller.getHaplotypeToReferenceSWParameters();
        let mut result = untrimmed
            .asAssemblyResultSet()
            .trimTo(&region)?
            .addGivenAlleles(&givenAlleles, args.maxMnpDistance, sw)?;
        if result.removeHaplotypesWithBadAlleles(&bad)? {
            warnOnce(HAPLOTYPE_DELETION_WARNING);
        }
        result.injectPileupEvents(
            &original.hardClippedPileupReads,
            args.pileupDetectionArgs,
            &good,
            &untrimmed.fullReferenceWithPadding,
            &untrimmed.paddedReferenceLoc,
            args.maxMnpDistance,
            sw,
        )?;
        let (kept, filtered) = filterNonPassingReads(region.reads, self, args)?;
        let perSampleFilteredReadList =
            splitRecordsBySample(samplesList, self.readsHeader, filtered)?;
        if !result.isVariationPresent() && !args.disableOptimizations {
            return Ok(AssembledRegion::ReferenceModelForNoVariation {
                VCpriors,
                needsFinalization: false,
            });
        }
        if args.dontGenotype {
            return Ok(AssembledRegion::NoCalls);
        }
        if kept.is_empty() && !args.disableOptimizations {
            return Ok(AssembledRegion::ReferenceModelForNoVariation {
                VCpriors,
                needsFinalization: false,
            });
        }
        let reads = splitRecordsBySample(samplesList, self.readsHeader, kept)?;
        Ok(AssembledRegion::Genotype(Box::new(GenotypingInput {
            VCpriors,
            givenAlleles,
            originalReads: &original.reads,
            assemblyResult: result,
            fullReferenceWithPadding: untrimmed.fullReferenceWithPadding,
            paddedReferenceLoc: untrimmed.paddedReferenceLoc,
            span: region.activeSpan,
            paddedSpan: region.paddedSpan,
            reads,
            perSampleFilteredReadList,
        })))
    }
}

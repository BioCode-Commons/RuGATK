//! Ordinary HaplotypeCallerEngine.callRegion after RegionPreparation and
//! through splitting the retained and filtered reads by sample.
use super::{no_variation::failsReadFilter, RegionDecision, RegionPreparation};
use crate::{
    alignment_utils::unclippedReadLength,
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    assembly_based_caller_utils_native::{
        assembleReads, splitRecordsBySample, AssemblyRegionReads,
    },
    assembly_region_native::AssemblyRegion,
    assembly_region_trimmer_native::{AssemblyRegionTrimmer, TrimmingPlan},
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
use ruhtsjdk::htsjdk::{samtools::{SAMFileHeader, SAMRecord}, variant::variantcontext::VariantContext};
use std::{borrow::Cow, collections::HashMap};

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

pub enum AssembledRegion<'a> {
    NoCalls,
    ReferenceModelForNoVariation {
        VCpriors: Vec<VariantContext>,
        needsFinalization: bool,
    },
    Genotype(Box<GenotypingInput<'a>>),
}

pub struct GenotypingInput<'a> {
    pub VCpriors: Vec<VariantContext>,
    /// Keep the original finalized region available for reference confidence.
    /// These records precede trimming and HMM realignment and are not cloned.
    pub originalHeader: &'a SAMFileHeader,
    pub originalReads: &'a [SAMRecord],
    pub originalSpan: SimpleInterval,
    pub originalPaddedSpan: SimpleInterval,
    pub originalIsActive: bool,
    /// Preserve forced alleles through assembly for the event genotyper.
    pub givenAlleles: Vec<Event>,
    /// Rebind to the original finalized region before computing GVCF flanks.
    pub trimmingPlan: TrimmingPlan,
    pub assemblyResult: GenotypingAssembly,
    pub fullReferenceWithPadding: Vec<u8>,
    pub paddedReferenceLoc: SimpleInterval,
    pub span: SimpleInterval,
    pub paddedSpan: SimpleInterval,
    /// Both vectors follow samplesList, including empty entries.
    pub reads: Vec<Vec<Cow<'a, SAMRecord>>>,
    pub perSampleFilteredReadList: Vec<Vec<Cow<'a, SAMRecord>>>,
}

impl GenotypingInput<'_> {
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
        let params = caller.getReadToHaplotypeSWParameters()?;
        let reads: Vec<_> = self.reads.iter().map(Vec::as_slice).collect();
        let replacements = crate::assembly_based_caller_utils_native::realignRecordsToTheirBestHaplotype(
            self.assemblyResult.getHaplotypeList(),
            readLikelihoods,
            &reads,
            false,
            self.assemblyResult.getReferenceHaplotype(),
            &self.paddedReferenceLoc,
            params,
        )?;
        let mut records: Vec<_> = self.reads.iter_mut().map(Vec::as_mut_slice).collect();
        crate::allele_likelihoods_native::changeEvidenceRecords(
            readLikelihoods,
            &mut records,
            replacements,
            Cow::Owned,
        )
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

impl<'span> RegionPreparation<'span> {
    /// Continue prepareCallRegion's decision without querying features
    /// twice. Pileup detection is lazy, in the same position as in the
    /// original method. The event vectors retain Java iteration order.
    /// The supplied logger handles the caller-wide one-shot warning.
    #[allow(clippy::too_many_arguments)]
    pub fn callRegionToAssembly<'r>(
        &self,
        decision: RegionDecision,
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
    ) -> HtsResult<AssembledRegion<'r>>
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
        if args.pileupDetectionArgs.generatePDHaplotypes
            || args.pileupDetectionArgs.debugPileupStdout
        {
            return Err(Failure(
                3,
                "This assembly path requires ordinary haplotypes without pileup debug output"
                    .into(),
            ));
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
            originalHeader: self.readsHeader,
            originalReads: &original.reads,
            originalSpan: self.span.clone(),
            originalPaddedSpan: original.paddedSpan.clone(),
            originalIsActive: self.isActive,
            givenAlleles,
            trimmingPlan: trim.toPlan(),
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

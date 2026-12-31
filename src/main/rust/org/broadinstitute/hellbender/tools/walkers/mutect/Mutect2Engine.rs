//! Mutect2 read filtering and shared assembly operations.
#![allow(non_snake_case)]
pub fn makeStandardMutect2ReadFilters() -> &'static [&'static str] {
    &[
        "MappingQualityReadFilter",
        "MappingQualityAvailableReadFilter",
        "MappingQualityNotZeroReadFilter",
        "MappedReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "PassesVendorQualityCheckReadFilter",
        "NonChimericOriginalAlignmentReadFilter",
        "NonZeroReferenceLengthAlignmentReadFilter",
        "ReadLengthReadFilter",
        "GoodCigarReadFilter",
        "WellformedReadFilter",
    ]
}

pub(crate) const READ_QUALITY_FILTER_THRESHOLD: i32 = 20;
pub(crate) const MIN_READ_LENGTH: i32 = 30;

// Both callers delegate sample grouping to AssemblyBasedCallerUtils and
// test for the presence of at least one called genotype in the same way.
pub use crate::assembly_based_caller_utils_native::splitReadsBySample;
pub use crate::haplotype_caller_engine_native::containsCalls;

use crate::{
    assembly_based_caller_utils_native::{
        cleanOverlappingReadPairsForSamples, MINIMUM_READ_LENGTH_AFTER_TRIMMING,
    },
    failure::HtsResult,
    m2_argument_collection::M2ArgumentCollection,
    queryname_sam::sam_error,
    read_walker_native::{
        library::{mate_unmapped as mateIsUnmapped, read_group},
        mapped,
    },
    sample_list::SampleList,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use std::{borrow::Borrow, collections::HashMap};

#[path = "Mutect2Engine/flow.rs"]
pub(crate) mod flow;
#[path = "Mutect2Engine/call_region.rs"]
mod call_region;
#[path = "Mutect2Engine/header.rs"]
mod header;
pub use call_region::Mutect2Engine;
#[path = "Mutect2Engine/samples.rs"]
mod samples;
pub use header::{
    makeVCFHeader, standardAnnotationDescriptions, NORMAL_SAMPLE_KEY_IN_VCF_HEADER,
    TUMOR_SAMPLE_KEY_IN_VCF_HEADER,
};
pub use samples::initializeSamples;

pub const HUGE_FRAGMENT_LENGTH: i32 = 1_000_000;

/// Keep the original order. An inactive or initially empty region goes to
/// the no-variation branch even though pair cleanup occurs before this test.
pub fn prepareCallRegion(
    reads: &mut Vec<SAMRecord>,
    active: bool,
    samples: &impl SampleList,
    header: &SAMFileHeader,
    args: &M2ArgumentCollection,
    remember: impl FnOnce(&[SAMRecord]) -> HtsResult<()>,
) -> HtsResult<bool> {
    cleanOverlappingReadPairsForSamples(
        reads,
        samples,
        header,
        false,
        Some(args.pcrSnvQual / 2),
        Some(args.pcrIndelQual / 2),
    )?;
    remember(reads)?;
    if !active || reads.is_empty() {
        return Ok(false);
    }
    removeUnmarkedDuplicates(reads, header)?;
    Ok(true)
}

/// Unlike HaplotypeCaller, Mutect2 counts soft-clipped bases in this filter.
pub fn removeReadStubs<R: Borrow<SAMRecord>>(reads: &mut Vec<R>) {
    reads.retain(|r| r.borrow().getReadLength() >= MINIMUM_READ_LENGTH_AFTER_TRIMMING);
}

/// Reads with a remote mate are grouped by sample and signed unclipped
/// start. Only a strict majority for one mate contig can keep a read.
pub fn removeUnmarkedDuplicates(
    reads: &mut Vec<SAMRecord>,
    header: &SAMFileHeader,
) -> HtsResult<()> {
    let mut candidates = HashMap::<(Option<&str>, i32), Vec<usize>>::new();
    for (index, read) in reads.iter().enumerate() {
        if !read.getReadPairedFlag() || mateIsUnmapped(read) {
            continue;
        }
        let placed = mapped(read);
        if placed
            && read.getMateReferenceName() == read.getReferenceName()
            && read.getInferredInsertSize().wrapping_abs() <= HUGE_FRAGMENT_LENGTH
        {
            continue;
        }
        let sample = header
            .getReadGroup(read_group(read)?)
            .and_then(|g| g.getSample());
        let start = if placed {
            read.getUnclippedStart().map_err(sam_error)?
        } else {
            0
        };
        let pos = if read.getFirstOfPairFlag().map_err(sam_error)? {
            start
        } else {
            start.wrapping_neg()
        };
        candidates.entry((sample, pos)).or_default().push(index);
    }
    if candidates.is_empty() {
        return Ok(());
    }
    let mut keep = vec![true; reads.len()];
    for group in candidates.values().filter(|g| g.len() > 1) {
        let mut contigs = HashMap::<&str, (usize, usize)>::new();
        for &i in group {
            keep[i] = false;
            contigs
                .entry(reads[i].getMateReferenceName())
                .or_insert((i, 0))
                .1 += 1;
        }
        if let Some(&(first, _)) = contigs.values().find(|(_, count)| *count > group.len() / 2) {
            // AssemblyRegion.removeAll compares records by SAM equality. A
            // removed record identical to the first also removes the first.
            keep[first] = true;
            for &i in group {
                if i != first && reads[first].equals(&reads[i]).map_err(sam_error)? {
                    keep[first] = false;
                    break;
                }
            }
        }
    }
    let mut iter = keep.into_iter();
    reads.retain(|_| iter.next().expect("one decision per record"));
    Ok(())
}

use crate::{
    assembly_based_caller_utils_native::AssemblyRegionReads,
    assembly_region_trimmer_native::AssemblyRegionTrimmer,
    base_vertex::GraphContext,
    haplotype_caller_engine_native::{
        eventsForRegion, AssembledRegion, AssemblyOptions, GenotypingInput, RegionDecision,
        RegionPreparation,
    },
    haplotype_event_native::Event,
    read_threading_assembler_native::ReadThreadingAssembler,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub fn emitReferenceConfidence(args: &M2ArgumentCollection) -> bool {
    args.emitReferenceConfidence != crate::reference_confidence_mode::ReferenceConfidenceMode::NONE
}

/// Mutect2.callRegion through the ordinary read-threading assembly and trim.
/// No-variation decisions retain the original reads for reference confidence.
#[allow(clippy::too_many_arguments)]
pub fn callRegionToAssembly<'span: 'r, 'r>(
    preparation: &RegionPreparation<'span>,
    region: &'r mut AssemblyRegionReads<'_>,
    samples: &impl SampleList,
    mtac: &M2ArgumentCollection,
    options: &AssemblyOptions<'_>,
    context: &mut ReferenceContext,
    window: &SimpleInterval,
    assembler: &ReadThreadingAssembler,
    trimmer: &AssemblyRegionTrimmer<'_>,
    graphs: &mut GraphContext,
    remember: impl FnOnce(&[SAMRecord]) -> HtsResult<()>,
    alleles: impl FnOnce() -> HtsResult<Vec<VariantContext>>,
    pileups: impl FnOnce() -> HtsResult<(Vec<Event>, Vec<Event>)>,
    warnOnce: impl FnMut(&str),
) -> HtsResult<AssembledRegion<'r>> {
    let active = prepareCallRegion(
        &mut region.reads,
        preparation.isActive,
        samples,
        preparation.readsHeader,
        mtac,
        remember,
    )?;
    let result = if active {
        let givenAlleles = eventsForRegion(None, &alleles()?, preparation.forceCallFiltered)?;
        preparation.callRegionToAssembly(
            RegionDecision::AssembleSomatic { givenAlleles },
            region,
            samples,
            options,
            context,
            window,
            assembler,
            trimmer,
            graphs,
            pileups,
            warnOnce,
        )?
    } else {
        AssembledRegion::ReferenceModelForNoVariation {
            VCpriors: vec![],
            needsFinalization: true,
        }
    };
    Ok(match result {
        AssembledRegion::ReferenceModelForNoVariation { .. } if !emitReferenceConfidence(mtac) => {
            AssembledRegion::NoCalls
        }
        other => other,
    })
}

/// In Mutect2, convert PairHMM likelihoods before resolving alignment ties.
pub fn computeAndRealignReadLikelihoods(
    region: &mut GenotypingInput<'_>,
    engine:&mut crate::pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    caller:&crate::assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
) -> HtsResult<Vec<crate::allele_likelihoods_native::SampleEvidenceLikelihoods>> {
    let mut likelihoods = region.computeReadLikelihoods(engine)?;
    let mut natural = false;
    crate::allele_likelihoods_native::switchToNaturalLog(&mut likelihoods, &mut natural)?;
    region.realignWithLogScale(&likelihoods, caller, natural)?;
    Ok(likelihoods)
}

impl crate::somatic_reference_confidence_model::SomaticReferenceConfidenceModel {
    pub(crate) fn referenceModelForNoVariation(
        &mut self,
        sample: &str,
        header: &SAMFileHeader,
        span: &SimpleInterval,
        reference: &mut ReferenceContext,
        region: &mut AssemblyRegionReads<'_>,
    ) -> HtsResult<Vec<VariantContext>> {
        use crate::assembly_based_caller_utils_native::{finalizeRegion, FinalizationOptions};
        finalizeRegion(
            region,
            header,
            sample,
            &FinalizationOptions {
                errorCorrectReads: false,
                dontUseSoftClippedBases: true,
                minTailQuality: 9,
                correctOverlappingBaseQualities: false,
                softClipLowQualityEnds: false,
                overrideSoftclipFragmentCheck: false,
                trackHardclippedReads: false,
            },
        )?;
        self.calculateRefConfidence(sample, header, span, reference, &region.reads, &[])
    }
    fn flankConfidence(
        &mut self,
        sample: &str,
        reference: &mut ReferenceContext,
        flank: crate::assembly_region_native::TrimmedRegion<'_>,
    ) -> HtsResult<Vec<VariantContext>> {
        // Clipping to a new padded span may expose low-quality tails.
        let mut region = AssemblyRegionReads {
            paddedSpan: &flank.paddedSpan,
            reads: flank
                .reads
                .into_iter()
                .map(std::borrow::Cow::into_owned)
                .collect(),
            hardClippedPileupReads: Vec::new(),
            finalized: false,
        };
        self.referenceModelForNoVariation(
            sample,
            flank.header,
            &flank.activeSpan,
            reference,
            &mut region,
        )
    }
    pub(crate) fn calledRegion(
        &mut self,
        sample: &str,
        g: &GenotypingInput<'_>,
        reference: &mut ReferenceContext,
        ll: &[crate::allele_likelihoods_native::SampleEvidenceLikelihoods],
        calls: Vec<VariantContext>,
    ) -> HtsResult<Vec<VariantContext>> {
        use crate::{
            assembly_region_native::AssemblyRegion, assembly_region_trimmer_native::Flank,
            variant_walker_base_native::internal,
        };
        if !containsCalls(&calls)? {
            return self.calculateRefConfidence(
                sample,
                g.originalHeader,
                &g.originalSpan,
                reference,
                g.originalReads,
                &[],
            );
        }
        let original = AssemblyRegion {
            activeSpan: &g.originalSpan,
            paddedSpan: &g.originalPaddedSpan,
            isActive: g.originalIsActive,
            header: g.originalHeader,
            reads: g.originalReads,
        };
        let trim = g.trimmingPlan.bind(&original)?;
        let mut result = Vec::with_capacity(g.originalSpan.size() as usize);
        match trim.nonVariantLeftFlankRegion()? {
            Some(Flank::Trimmed(left)) => {
                result.extend(self.flankConfidence(sample, reference, left)?)
            }
            Some(Flank::Original(_)) => return Err(internal("Called region has no variation")),
            None => {}
        }
        let center = ll[0]
            .evidence()
            .iter()
            .map(|&i| {
                g.reads[0]
                    .get(i)
                    .map(|r| r.as_ref())
                    .ok_or_else(|| internal("Somatic read index outside realigned evidence"))
            })
            .collect::<HtsResult<Vec<_>>>()?;
        result.extend(self.calculateRefConfidence(
            sample,
            g.originalHeader,
            &g.span,
            reference,
            &center,
            &calls,
        )?);
        if let Some(right) = trim.nonVariantRightFlankRegion()? {
            result.extend(self.flankConfidence(sample, reference, right)?);
        }
        Ok(result)
    }
}

#[cfg(test)]
mod read_tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMReadGroupRecord, SAMSequenceRecord, SAMTagValue};
    use std::sync::Arc;

    fn header() -> Arc<SAMFileHeader> {
        let mut h = SAMFileHeader::new();
        for contig in ["20", "21", "22"] {
            h.addSequence(SAMSequenceRecord::new(contig, 2_000_000).unwrap())
                .unwrap();
        }
        for name in ["N0", "T0"] {
            let mut rg = SAMReadGroupRecord::new(name);
            rg.setSample(Some(name));
            h.addReadGroup(rg).unwrap();
        }
        Arc::new(h)
    }
    fn read(h: &Arc<SAMFileHeader>, name: &str, sample: &str, mate: &str) -> SAMRecord {
        let mut r = SAMRecord::new(h.clone());
        r.setReadName(name);
        r.setAttribute("RG", SAMTagValue::String(sample.into()))
            .unwrap();
        r.setReferenceName("20").unwrap();
        r.setAlignmentStart(100);
        r.setCigarString("10M");
        r.setReadString("AAAAAAAAAA");
        r.setBaseQualities(vec![35; 10]);
        r.setFlags(65);
        r.setMateReferenceName(mate).unwrap();
        r.setMateAlignmentStart(500);
        r
    }
    #[test]
    fn remote_mates_require_a_strict_majority_within_sample_and_pair_end() {
        let h = header();
        let mut v = vec![
            read(&h, "a", "T0", "21"),
            read(&h, "b", "N0", "22"),
            read(&h, "c", "T0", "22"),
            read(&h, "d", "N0", "21"),
            read(&h, "e", "T0", "21"),
            read(&h, "f", "T0", "22"),
        ];
        v[5].setFlags(129);
        removeUnmarkedDuplicates(&mut v, &h).unwrap();
        assert_eq!(
            v.iter()
                .map(|r| r.getReadName().unwrap())
                .collect::<Vec<_>>(),
            ["a", "f"]
        );
        let mut equal = vec![v[0].clone(), v[0].clone()];
        removeUnmarkedDuplicates(&mut equal, &h).unwrap();
        assert!(equal.is_empty());
    }
    #[test]
    fn short_read_threshold_counts_soft_clips() {
        let h = header();
        let mut r = read(&h, "a", "T0", "20");
        r.setCigarString("4S6M");
        let mut stub = read(&h, "b", "T0", "20");
        stub.setReadString("AAAAAAAAA");
        stub.setCigarString("9M");
        stub.setBaseQualities(vec![35; 9]);
        let mut v = vec![r, stub];
        removeReadStubs(&mut v);
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].getReadName(), Some("a"));
    }
}

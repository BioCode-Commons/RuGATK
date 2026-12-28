//! HC no-variation arm with optional AssemblyBasedCallerUtils.finalizeRegion.
//! One sample and no debug writer.
use super::called::GenotypedRegion;
#[cfg(feature = "gkl-bgzf")]
use crate::reference_confidence_model::native::RegionPriors;
use crate::{
    alignment_utils::unclippedReadLength,
    assembly_based_caller_utils_native::{
        finalizeRegion, AssemblyRegionReads, FinalizationOptions, ReferenceEvidence,
    },
    clipping_op_native::iterElements,
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error},
    read_walker_native::library::{read_group, Filter},
    reference_confidence_model::native::{
        ConfidenceError, RefVsAnyModel, ReferenceConfidenceModel, ReferenceConfidenceRegion,
        ReferenceRead,
    },
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    vector_logless_pairhmm_native::Haplotype,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMRecord},
    variant::variantcontext::VariantContext,
};
use std::borrow::{Borrow, Cow};

const READ_LENGTH_FILTER_THRESHOLD: i32 = 10;

pub struct FinalizedAssemblyRegion<'a, R = SAMRecord> {
    pub header: &'a SAMFileHeader,
    pub span: &'a SimpleInterval,
    pub paddedSpan: &'a SimpleInterval,
    pub reads: &'a mut Vec<R>,
    pub sample: &'a str,
    pub ploidy: i32,
    pub mappingQualityThreshold: i32,
    pub keepRG: Option<&'a str>,
    pub useSoftClippedBases: bool,
    pub indelInformativeDepthIndelSize: i32,
}

pub(super) fn failsReadFilter(
    rec:&SAMRecord,
    readLength:i32,
    header:&SAMFileHeader,
    mappingQualityThreshold:i32,
    keepRG:Option<&str>,
) -> HtsResult<bool> {
    if readLength < READ_LENGTH_FILTER_THRESHOLD
        || rec.getMappingQuality() < mappingQualityThreshold
        || !Filter::MateOnSameContigOrNoMappedMate.test(rec, header.getSequenceDictionary(), false)? {
        return Ok(true);
    }
    if let Some(id) = keepRG {
        return Ok(read_group(rec)?.ok_or_else(||exception(
            "java.lang.NullPointerException",
            "Cannot invoke \"String.equals(Object)\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getReadGroup()\" is null"
        ))? != id);
    }
    Ok(false)
}

/// In referenceModelForNoVariation the returned set of rejected reads is
/// unused. Record decisions first so a failing predicate leaves the region
/// intact. The surviving reads retain the same order as removeAll.
pub fn filterNonPassingReads<R: Borrow<SAMRecord>>(
    region: &mut FinalizedAssemblyRegion<'_, R>,
) -> HtsResult<()> {
    let mut rejected = Vec::new();
    for (i, rec) in region.reads.iter().enumerate() {
        let rec = rec.borrow();
        if failsReadFilter(
            rec,
            unclippedReadLength(rec)?,
            region.header,
            region.mappingQualityThreshold,
            region.keepRG,
        )? {
            rejected.push(i);
        }
    }
    if !rejected.is_empty() {
        let mut gone = rejected.into_iter().peekable();
        let mut i = 0;
        region.reads.retain(|_| {
            let keep = gone.next_if_eq(&i).is_none();
            i += 1;
            keep
        });
    }
    Ok(())
}

/// No priors and no variant calls: the dummy likelihoods contain the one
/// reference haplotype and the retained evidence. No likelihood matrix is
/// accessed by calculateRefConfidence.
pub fn referenceModelForNoVariation<R: Borrow<SAMRecord>>(
    model: &mut ReferenceConfidenceModel,
    snps: &mut RefVsAnyModel,
    referenceReader: &mut ReferenceContext,
    region: FinalizedAssemblyRegion<'_, R>,
    emitReferenceConfidence: bool,
) -> Result<Vec<VariantContext>, ConfidenceError> {
    referenceModelForNoVariationWithPriors(
        model,
        snps,
        referenceReader,
        region,
        emitReferenceConfidence,
        #[cfg(feature = "gkl-bgzf")]
        None,
    )
}

pub fn referenceModelForNoVariationWithPriors<R: Borrow<SAMRecord>>(
    model: &mut ReferenceConfidenceModel,
    snps: &mut RefVsAnyModel,
    referenceReader: &mut ReferenceContext,
    mut region: FinalizedAssemblyRegion<'_, R>,
    emitReferenceConfidence: bool,
    #[cfg(feature = "gkl-bgzf")] priors: Option<&RegionPriors<'_>>,
) -> Result<Vec<VariantContext>, ConfidenceError> {
    if !emitReferenceConfidence {
        return Ok(Vec::new());
    }
    filterNonPassingReads(&mut region).map_err(ConfidenceError::Failure)?;

    // Here paddedReferenceLoc is exactly region.getPaddedSpan(). The
    // reference alignment starts at offset 0 and spans the normalized FASTA
    // bases. Only the sequence and Haplotype equality participate below.
    let paddedLoc = region.paddedSpan;
    let bases = referenceReader
        .getBases(
            paddedLoc.getContig(),
            paddedLoc.getStart(),
            paddedLoc.getEnd(),
        )
        .map_err(ConfidenceError::Failure)?;
    let refHaplotype = Haplotype {
        bases: &bases,
        reference: true,
        uniquenessValue: 0,
    };
    let haplotypes = [refHaplotype];
    for read in &*region.reads {
        let id = read_group(read.borrow()).map_err(ConfidenceError::Failure)?;
        if region
            .header
            .getReadGroup(id)
            .and_then(|group| group.getSample())
            != Some(region.sample)
        {
            return Err(ConfidenceError::Failure(Failure(
                69,
                "HC confidence requires evidence assigned to the selected sample".into(),
            )));
        }
    }
    let sites = calculateRegionConfidence(
        model,
        snps,
        GenotypedRegion {
            header: region.header,
            span: region.span,
            paddedSpan: paddedLoc,
            reads: region.reads,
            sample: region.sample,
            ploidy: region.ploidy,
            useSoftClippedBases: region.useSoftClippedBases,
            indelInformativeDepthIndelSize: region.indelInformativeDepthIndelSize,
            refHaplotype,
            calledHaplotypes: &haplotypes,
            variantCalls: &[],
        },
        #[cfg(feature = "gkl-bgzf")]
        priors,
    )?;
    Ok(sites.into_iter().map(Cow::into_owned).collect())
}

/// Both flanks and the genotyped center share the same pileup extraction.
/// Borrowing intact flanking reads avoids materializing another SAM record.
pub(super) fn calculateRegionConfidence<'v, R: Borrow<SAMRecord>>(
    model: &mut ReferenceConfidenceModel,
    snps: &mut RefVsAnyModel,
    region: GenotypedRegion<'_, 'v, R>,
    #[cfg(feature = "gkl-bgzf")] priors: Option<&RegionPriors<'_>>,
) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
    // Complete CIGAR decoding before reading any os/oe tags or adaptor
    // bounds, as before. Elements are immutable for this entire region.
    let mut lengths = Vec::with_capacity(region.reads.len());
    let mut storage = Vec::with_capacity(region.reads.len());
    for record in region.reads {
        let cigar = record.borrow().getCigar().map_err(sam_error)
            .map_err(ConfidenceError::Failure)?;
        let ops = iterElements(cigar);
        lengths.push(ops.len());
        storage.extend(ops);
    }

    let mut plain = Vec::new();
    let mut masked = Vec::new();
    if region.useSoftClippedBases {
        plain.reserve(lengths.len());
    } else {
        masked.reserve(lengths.len());
    }
    let mut rest = storage.as_slice();
    for (rec, length) in region.reads.iter().zip(lengths) {
        let (cigar, tail) = rest.split_at(length);
        rest = tail;
        let rec = rec.borrow();
        let read = ReferenceRead::new(
            rec.getReadBases().unwrap_or_default(),
            rec.getBaseQualities().unwrap_or_default(),
            cigar,
        );
        if region.useSoftClippedBases {
            plain.push(ReferenceEvidence::new(rec, read).map_err(ConfidenceError::Failure)?);
        } else {
            let read = read.withOriginalSoftClipTags(rec);
            masked.push(ReferenceEvidence::new(rec, read).map_err(ConfidenceError::Failure)?);
        }
    }
    let input = ReferenceConfidenceRegion {
        refHaplotype: region.refHaplotype,
        calledHaplotypes: region.calledHaplotypes,
        header: region.header,
        span: region.span,
        paddedSpan: region.paddedSpan,
        samples: &[region.sample],
        ploidy: region.ploidy,
        evidence: &mut plain,
        variantCalls: region.variantCalls,
        indelInformativeDepthIndelSize: region.indelInformativeDepthIndelSize,
    };
    if region.useSoftClippedBases {
        #[cfg(feature = "gkl-bgzf")]
        if let Some(priors) = priors {
            return model.calculateRefConfidenceWithPriors(snps, input, priors);
        }
        model.calculateRefConfidence(snps, input)
    } else {
        let input = ReferenceConfidenceRegion {
            evidence: &mut masked,
            refHaplotype: input.refHaplotype,
            calledHaplotypes: input.calledHaplotypes,
            header: input.header,
            span: input.span,
            paddedSpan: input.paddedSpan,
            samples: input.samples,
            ploidy: input.ploidy,
            variantCalls: input.variantCalls,
            indelInformativeDepthIndelSize: input.indelInformativeDepthIndelSize,
        };
        model.calculateRefConfidenceFromTags(
            snps,
            input,
            #[cfg(feature = "gkl-bgzf")]
            priors,
        )
    }
}

/// Inputs for one HC reference-only region, before optional finalization.
/// Ploidy is already resolved by the local genotyping engine for this span.
/// No auxiliary debug writer is used here.
pub struct NoVariationRegion<'a, 'r> {
    pub region: &'a mut AssemblyRegionReads<'r>,
    pub header: &'a SAMFileHeader,
    pub span: &'a SimpleInterval,
    pub sample: &'a str,
    pub ploidy: i32,
    pub mappingQualityThreshold: i32,
    pub keepRG: Option<&'a str>,
    pub indelInformativeDepthIndelSize: i32,
    pub finalization: &'a FinalizationOptions,
}

/// Both tracks are finalized together. Only the primary track participates
/// in the subsequent HC non-passing read filter and reference model.
pub fn referenceModelForNoVariationWithFinalization(
    model: &mut ReferenceConfidenceModel,
    snps: &mut RefVsAnyModel,
    referenceReader: &mut ReferenceContext,
    input: NoVariationRegion<'_, '_>,
    needsToBeFinalized: bool,
    emitReferenceConfidence: bool,
) -> Result<Vec<VariantContext>, ConfidenceError> {
    referenceModelForNoVariationWithFinalizationAndPriors(
        model,
        snps,
        referenceReader,
        input,
        needsToBeFinalized,
        emitReferenceConfidence,
        #[cfg(feature = "gkl-bgzf")]
        None,
    )
}

pub fn referenceModelForNoVariationWithFinalizationAndPriors(
    model: &mut ReferenceConfidenceModel,
    snps: &mut RefVsAnyModel,
    referenceReader: &mut ReferenceContext,
    input: NoVariationRegion<'_, '_>,
    needsToBeFinalized: bool,
    emitReferenceConfidence: bool,
    #[cfg(feature = "gkl-bgzf")] priors: Option<&RegionPriors<'_>>,
) -> Result<Vec<VariantContext>, ConfidenceError> {
    if !emitReferenceConfidence {
        return Ok(Vec::new());
    }
    if needsToBeFinalized {
        finalizeRegion(input.region, input.header, input.sample, input.finalization)
            .map_err(ConfidenceError::Failure)?;
    }
    referenceModelForNoVariationWithPriors(
        model,
        snps,
        referenceReader,
        FinalizedAssemblyRegion {
            header: input.header,
            span: input.span,
            paddedSpan: input.region.paddedSpan,
            reads: &mut input.region.reads,
            sample: input.sample,
            ploidy: input.ploidy,
            mappingQualityThreshold: input.mappingQualityThreshold,
            keepRG: input.keepRG,
            useSoftClippedBases: !input.finalization.overrideSoftclipFragmentCheck,
            indelInformativeDepthIndelSize: input.indelInformativeDepthIndelSize,
        },
        true,
        #[cfg(feature = "gkl-bgzf")]
        priors,
    )
}

//! HaplotypeCallerEngine.callRegion after genotyping, in single-sample
//! reference confidence mode. No posterior priors or per-interval ploidy.
use super::no_variation::{
    calculateRegionConfidence, referenceModelForNoVariation, FinalizedAssemblyRegion,
};
use crate::{
    assembly_region_native::TrimmedRegion,
    assembly_region_trimmer_native::{Flank, Result as TrimmingResult},
    failure::HtsResult,
};
use crate::{
    reference_confidence_model::native::{
        ConfidenceError, RefVsAnyModel, ReferenceConfidenceModel,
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

/// A read likelihood projection for one sample. The evidence in this
/// region has already been realigned to haplotypes, unlike the reads that
/// will be taken from the original assembly region for either flank.
pub struct GenotypedRegion<'a, 'v, R = SAMRecord> {
    pub header: &'a SAMFileHeader,
    pub span: &'a SimpleInterval,
    pub paddedSpan: &'a SimpleInterval,
    pub reads: &'a [R],
    pub sample: &'a str,
    pub ploidy: i32,
    pub useSoftClippedBases: bool,
    pub indelInformativeDepthIndelSize: i32,
    pub refHaplotype: Haplotype<'a>,
    pub calledHaplotypes: &'a [Haplotype<'a>],
    pub variantCalls: &'v [VariantContext],
}

pub fn containsCalls(calls: &[VariantContext]) -> HtsResult<bool> {
    for call in calls {
        if call
            .getGenotypes()
            .iterator()
            .map_err(super::failure)?
            .any(|gt| gt.isCalled())
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Called after containsCalls returned true. Without any called genotypes
/// HC runs referenceModelForNoVariation on the original, untrimmed region
/// instead, independently of the trimmed variant span.
pub fn referenceModelForCalledRegion<'v, R: Borrow<SAMRecord>>(
    model: &mut ReferenceConfidenceModel,
    snps: &mut RefVsAnyModel,
    referenceReader: &mut ReferenceContext,
    trimmingResult: &TrimmingResult<'_, '_>,
    input: GenotypedRegion<'_, 'v, R>,
    mappingQualityThreshold: i32,
    keepRG: Option<&str>,
) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
    let sample = input.sample;
    let ploidy = input.ploidy;
    let useSoftClippedBases = input.useSoftClippedBases;
    let indelInformativeDepthIndelSize = input.indelInformativeDepthIndelSize;
    let mut calculateFlank = |model: &mut ReferenceConfidenceModel,
                              snps: &mut RefVsAnyModel,
                              mut flank: TrimmedRegion<'_>| {
        referenceModelForNoVariation(
            model,
            snps,
            referenceReader,
            FinalizedAssemblyRegion {
                header: flank.header,
                span: &flank.activeSpan,
                paddedSpan: &flank.paddedSpan,
                reads: &mut flank.reads,
                sample,
                ploidy,
                mappingQualityThreshold,
                keepRG,
                useSoftClippedBases,
                indelInformativeDepthIndelSize,
            },
            true,
        )
    };
    let mut result = Vec::new();
    match trimmingResult
        .nonVariantLeftFlankRegion()
        .map_err(ConfidenceError::Failure)?
    {
        Some(Flank::Trimmed(left)) => result.extend(
            calculateFlank(model, snps, left)?
                .into_iter()
                .map(Cow::Owned),
        ),
        Some(Flank::Original(_)) => {
            return Err(ConfidenceError::Failure(crate::queryname_sam::exception(
                "java.lang.IllegalStateException",
                "There is no variation present.",
            )))
        }
        None => {}
    }
    let center = calculateRegionConfidence(model, snps, input)?;
    if result.is_empty() {
        result = center;
    } else {
        result.extend(center);
    }
    if let Some(right) = trimmingResult
        .nonVariantRightFlankRegion()
        .map_err(ConfidenceError::Failure)?
    {
        result.extend(
            calculateFlank(model, snps, right)?
                .into_iter()
                .map(Cow::Owned),
        );
    }
    Ok(result)
}

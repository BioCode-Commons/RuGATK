//! HaplotypeCaller activity detection. The caller has already
//! resolved forced alleles and selected the active genotyper for the locus.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state::{ActivityProfileState, Type},
    allele_frequency_calculator_native::AlleleFrequencyCalculator,
    failure::{Failure, HtsResult},
    genotyping_engine_native::calculateSingleSampleRefVsAnyActiveStateProfileValue,
    math_utils::{maxElementIndex, RunningAverage},
    pileup_element::{PileupReadBases, PileupReadQualities},
    read_pileup::ReadPileup,
    reference_confidence_model::native::{ConfidenceError, RefVsAnyModel},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypeLikelihoods, VariantContextError};

const AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD: f64 = 6.0;

/// The single-sample shortcut uses the entire input pileup. If pileup
/// detection is enabled, the caller must first annotate mismatch percentages
/// on the reads in that pileup, just as in HaplotypeCallerEngine.isActive.
#[allow(clippy::too_many_arguments)]
pub fn isActive<R: PileupReadBases + PileupReadQualities + ?Sized>(
    referenceConfidenceModel: &mut RefVsAnyModel,
    calculator: &AlleleFrequencyCalculator,
    locus: SimpleInterval,
    forcedAllele: bool,
    pileup: Option<&ReadPileup<R>>,
    refBase: u8,
    ploidy: i32,
    minBaseQualityScore: i8,
    activeRegionAltMultiplier: f64,
) -> Result<ActivityProfileState, ConfidenceError> {
    if forcedAllele {
        return ActivityProfileState::new(locus, 1.0).map_err(ConfidenceError::Failure);
    }
    let Some(pileup) = pileup.filter(|p| !p.elements().is_empty()) else {
        return ActivityProfileState::new(locus, 0.0).map_err(ConfidenceError::Failure);
    };
    let mut averageHQSoftClips = RunningAverage::default();
    let pls = referenceConfidenceModel.calcActivityPLs(
        ploidy,
        pileup,
        refBase,
        minBaseQualityScore,
        &mut averageHQSoftClips,
        activeRegionAltMultiplier,
    )?;
    isActiveFromPLs(calculator, locus, &pls, averageHQSoftClips.mean())
    .map_err(ConfidenceError::Failure)
}

fn failure(e: impl Into<VariantContextError>) -> Failure {
    let e = e.into();
    Failure(
        3,
        match e.getMessage() {
            Some(message) => format!("{}: {message}", e.className()),
            None => e.className().into(),
        },
    )
}

pub fn isActiveSingleSample(
    calculator: &AlleleFrequencyCalculator,
    locus: SimpleInterval,
    genotypeLikelihoods: Vec<f64>,
    averageHQSoftClips: f64,
) -> HtsResult<ActivityProfileState> {
    // GenotypeBuilder.PL(double[]) stores integer PLs. Both activity scores
    // use the vector reconstructed by Genotype.getLikelihoods(), not the raw
    // pileup likelihoods. Read this immutable vector only once.
    let gl = GenotypeLikelihoods::fromLog10Likelihoods(genotypeLikelihoods);
    let pls = gl
        .getAsPLs()
        .map_err(failure)?
        .expect("numeric genotype likelihoods");
    isActiveFromPLs(calculator, locus, &pls, averageHQSoftClips)
}

fn isActiveFromPLs(
    calculator: &AlleleFrequencyCalculator,
    locus: SimpleInterval,
    pls: &[i32],
    averageHQSoftClips: f64,
) -> HtsResult<ActivityProfileState> {
    let rounded = GenotypeLikelihoods::fromPLs(pls);
    let gts = rounded
        .getAsVector()
        .map_err(failure)?
        .expect("PL-derived genotype likelihoods");
    let probability = calculateSingleSampleRefVsAnyActiveStateProfileValue(calculator, Some(gts))?;
    activityState(locus, probability, averageHQSoftClips, gts)
}

fn activityState(
    locus: SimpleInterval,
    probability: f64,
    averageHQSoftClips: f64,
    gts: &[f64],
) -> HtsResult<ActivityProfileState> {
    let result = if averageHQSoftClips > AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD {
        Type::HighQualitySoftClips
    } else {
        Type::None
    };
    let mut output =
        ActivityProfileState::withResult(locus, probability, result, Some(averageHQSoftClips))?;
    let max = maxElementIndex(gts)?;
    output.setOriginalActiveProb(gts[max] - gts[0]);
    Ok(output)
}

#[path = "assembly_debug.rs"]
mod assembly_debug;
pub(crate) use assembly_debug::AssemblyDebugOutStream;

#[path = "assemble.rs"]
mod assemble;
pub use assemble::{
    prepareStreamedRegion, AssembledRegion, AssemblyOptions, GenotypingInput, PreparedStreamRegion,
};

#[path = "no_variation.rs"]
mod no_variation;
pub use no_variation::{
    filterNonPassingReads, referenceModelForNoVariation, referenceModelForNoVariationWithFinalization,
    FinalizedAssemblyRegion, NoVariationRegion,
};

#[path = "called.rs"]
mod called;
pub use called::{
    containsCalls, referenceModelForCalledRegion, referenceModelForCalledRegionWithPloidy,
    GenotypedRegion,
};
#[cfg(feature = "gkl-bgzf")]
pub use called::referenceModelForCalledRegionWithPriors;
#[cfg(feature = "gkl-bgzf")]
pub use no_variation::{
    referenceModelForNoVariationWithPriors, referenceModelForNoVariationWithFinalizationAndPriors,
};

/// The force-calling stage in callRegion, after the active-region check.
/// Input is FeatureContext.getValues(alleles) over the **padded** span.
/// The lower bound is applied after splitting. The Java stream deliberately
/// keeps events starting after the active span but inside its right padding.
pub fn givenAllelesForRegion<'a>(
    region: &SimpleInterval,
    features: impl IntoIterator<Item = &'a ruhtsjdk::htsjdk::variant::variantcontext::VariantContext>,
    forceCallFiltered: bool,
) -> HtsResult<Vec<crate::haplotype_event_native::Event>> {
    prepare::eventsForRegion(Some(region.getStart()), features, forceCallFiltered)
}

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "bamout.rs"]
mod bamout;
#[cfg(not(feature = "htsjdk-jni"))]
pub use bamout::{calledHaplotypeSet, writeBamOutput, writeBamOutputCow, writeBamOutputForRegion};

#[path = "prepare.rs"]
mod prepare;
pub use prepare::{
    initializeSamples, removeReadsFromAllSamplesExcept, HaplotypeCallerFeatures, RegionDecision,
    RegionPreparation, SampleSelection, SupportingVariants,
};

#[path = "ploidy.rs"]
mod ploidy;
pub use ploidy::PloidyRegions;

#[path = "input.rs"]
mod input;
pub use input::{makeStandardHCReadFilters, makeStandardHCReadTransformer, HCReadFilters, DEFAULT_READ_QUALITY_FILTER_THRESHOLD};

#[path = "header.rs"]
mod header;
pub use header::{
    getStandardHaplotypeCallerAnnotationGroups, makeVCFHeader, makeVCFWriter,
    standardAnnotationDescriptions, writeHeader, HaplotypeCallerWriter, HeaderArguments,
};

#[path = "initialize.rs"]
mod initialize;
pub use initialize::{ActiveGenotypers, ActiveRegionArguments, InitializationArguments};

#[path = "activity.rs"]
mod activity;
pub use activity::{ActiveRegionEvaluationGenotyper, SampleLikelihoods};

#[path = "evaluator.rs"]
mod evaluator;
pub use evaluator::{ActivityAlleles, HaplotypeCallerActivityEvaluator, HaplotypeCallerFeatureEvaluator};

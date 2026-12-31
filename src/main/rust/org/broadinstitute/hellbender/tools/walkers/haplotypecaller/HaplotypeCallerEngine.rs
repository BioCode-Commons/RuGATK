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
    let result = referenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny(
        ploidy,
        pileup,
        refBase,
        minBaseQualityScore,
        Some(&mut averageHQSoftClips),
        activeRegionAltMultiplier,
    )?;
    isActiveSingleSample(
        calculator,
        locus,
        result.genotypeLikelihoods,
        averageHQSoftClips.mean(),
    )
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
    let rounded = GenotypeLikelihoods::fromPLs(&pls);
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

#[path = "HaplotypeCallerEngine/assembly_events.rs"]
mod assembly_events;

#[path = "HaplotypeCallerEngine/assemble.rs"]
mod assemble;
pub use assemble::{AssembledRegion, AssemblyOptions, GenotypingInput};

#[path = "HaplotypeCallerEngine/no_variation.rs"]
mod no_variation;
pub use no_variation::{
    filterNonPassingReads, referenceModelForNoVariation, referenceModelForNoVariationWithFinalization,
    FinalizedAssemblyRegion, NoVariationRegion,
};

#[path = "HaplotypeCallerEngine/called.rs"]
mod called;
pub use called::{containsCalls, referenceModelForCalledRegion, GenotypedRegion};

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

#[path = "HaplotypeCallerEngine/bamout.rs"]
mod bamout;
pub use bamout::{calledHaplotypeSet, writeBamOutput};

#[path = "HaplotypeCallerEngine/prepare.rs"]
mod prepare;
pub(crate) use prepare::eventsForRegion;
pub use prepare::{initializeSamples, removeReadsFromAllSamplesExcept, RegionDecision, RegionPreparation, SampleSelection};

#[path = "HaplotypeCallerEngine/ploidy.rs"]
mod ploidy;
pub use ploidy::PloidyRegions;

#[path = "HaplotypeCallerEngine/input.rs"]
mod input;
pub use input::{makeStandardHCReadFilters, makeStandardHCReadTransformer, HCReadFilters, DEFAULT_READ_QUALITY_FILTER_THRESHOLD};

#[path = "HaplotypeCallerArgumentCollection.rs"]
mod caller_arguments;
pub use caller_arguments::{ActiveRegionArguments, HeaderArguments, InitializationArguments};

#[path = "HaplotypeCaller.rs"]
mod caller;
pub use caller::{getStandardHaplotypeCallerAnnotationGroups, standardAnnotationDescriptions,
    standardCallAnnotations, OrdinaryAnnotationSelection};

#[path = "HaplotypeCallerEngine/header.rs"]
mod header;
pub use header::makeVCFHeader;

#[path = "HaplotypeCallerEngine/initialize.rs"]
mod initialize;
pub use initialize::ActiveGenotypers;

#[path = "HaplotypeCallerEngine/activity.rs"]
mod activity;
pub use activity::{ActiveRegionEvaluationGenotyper, SampleLikelihoods};

#[path = "HaplotypeCallerEngine/evaluator.rs"]
mod evaluator;
pub use evaluator::{ActivityAlleles, HaplotypeCallerActivityEvaluator};

#[path = "HaplotypeCallerEngine/genotype.rs"]
mod genotype;
pub use genotype::GenotypedCalls;

#[path = "HaplotypeCallerEngine/confidence.rs"]
mod confidence;
pub use confidence::OrdinaryReferenceConfidenceOptions;

#[path = "HaplotypeCallerEngine/writer.rs"]
mod writer;
pub use writer::{defaultGQBands, HaplotypeCallerWriter};

#[path = "HaplotypeCallerEngine/driver.rs"]
mod driver;
pub use driver::runOrdinary;
pub(crate) use driver::run_cli_os;
pub(crate) use driver::{run_spark_cli_os, run_spark_stage, spark_fields, validate_args, validate_caller_options};
#[cfg(feature = "gkl-bgzf")]
pub(crate) use driver::run_ramped_cli_os;

/// Format parser and user errors with the same status and decoration as
/// the other native variant walkers. Keep the fallible library entry separate.
#[allow(non_snake_case)]
pub fn runOrdinaryCli(args: &[String]) -> std::process::ExitCode {
    crate::variant_walker::native::report(runOrdinary(args))
}

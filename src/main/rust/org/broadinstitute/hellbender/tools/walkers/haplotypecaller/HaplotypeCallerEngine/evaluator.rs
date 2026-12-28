//! AssemblyRegionEvaluator for ordinary HC activity. A borrowed read shard
//! cannot attach MZ tags, so pileup-detection mode uses the owned-read API.
use super::{
    ActiveGenotypers, ActiveRegionEvaluationGenotyper, ActivityProfileState, ConfidenceError,
    Failure, HtsResult, PloidyRegions, ReadPileup, RefVsAnyModel, SimpleInterval,
};
use crate::{
    alignment_utils::AlignmentError,
    assembly_region_evaluator::{AlignmentContext, AssemblyRegionEvaluator, FeatureContext},
    has_genome_location::HasGenomeLocation,
    reference_context_native::ReferenceContext,
};

/// FeatureContext.getValues(alleles, ref), including the caller's choice
/// of whether filtered records should trigger forced activity.
pub type ActivityAlleles<'a> = &'a mut dyn FnMut(&SimpleInterval) -> HtsResult<bool>;

pub struct HaplotypeCallerActivityEvaluator<'a> {
    pub genotypers: &'a mut ActiveGenotypers<ActiveRegionEvaluationGenotyper>,
    pub ploidyRegions: &'a PloidyRegions,
    pub referenceConfidenceModel: &'a mut RefVsAnyModel,
    pub assumedSingleSample: Option<&'a str>,
    pub minBaseQualityScore: i8,
    pub activeRegionAltMultiplier: f64,
    pub warn: &'a mut dyn FnMut(&str),
}

fn activityFailure(error: ConfidenceError) -> Failure {
    use crate::queryname_sam::exception;
    match error {
        ConfidenceError::Failure(failure) => failure,
        ConfidenceError::Alignment(error) => {
            let class = match error {
                AlignmentError::IllegalArgument(_) => "java.lang.IllegalArgumentException",
                AlignmentError::NegativeArraySize(_) => "java.lang.NegativeArraySizeException",
                AlignmentError::ArrayIndexOutOfBounds(_) => {
                    "java.lang.ArrayIndexOutOfBoundsException"
                }
                AlignmentError::OutOfMemory => "java.lang.OutOfMemoryError",
            };
            exception(class, error)
        }
        // IDL evidence is exclusive to reference confidence emission and
        // must never be requested by the ref-vs-any activity model.
        ConfidenceError::Evidence(e) => {
            exception("java.lang.IllegalStateException", format!("{e:?}"))
        }
    }
}

impl AssemblyRegionEvaluator<ActivityAlleles<'_>> for HaplotypeCallerActivityEvaluator<'_> {
    fn needsActivityReads(&self) -> bool {
        true
    }

    fn isActive(
        &mut self,
        locusPileup: AlignmentContext<'_>,
        reference: Option<&mut ReferenceContext>,
        features: FeatureContext<'_, ActivityAlleles<'_>>,
    ) -> HtsResult<ActivityProfileState> {
        self.isActiveWithAlleles(locusPileup, reference, || match features.features {
            Some(overlap) => overlap(features.interval),
            None => Ok(false),
        })
    }
}

/// For a single-machine assembly iterator using the same variant reader
/// at each locus and when preparing the associated padded assembly region.
pub struct HaplotypeCallerFeatureEvaluator<'a> {
    pub activity: HaplotypeCallerActivityEvaluator<'a>,
    pub forceCallFiltered: bool,
}

impl AssemblyRegionEvaluator<super::HaplotypeCallerFeatures> for HaplotypeCallerFeatureEvaluator<'_> {
    fn needsActivityReads(&self) -> bool {
        true
    }

    fn isActive(
        &mut self,
        locusPileup: AlignmentContext<'_>,
        reference: Option<&mut ReferenceContext>,
        features: FeatureContext<'_, super::HaplotypeCallerFeatures>,
    ) -> HtsResult<ActivityProfileState> {
        let filtered = self.forceCallFiltered;
        self.activity.isActiveWithAlleles(locusPileup, reference, || match features.features {
            Some(source) => source.hasActivityAlleles(features.interval, filtered),
            None => Ok(false),
        })
    }
}

impl HaplotypeCallerActivityEvaluator<'_> {
    fn isActiveWithAlleles(
        &mut self,
        locusPileup: AlignmentContext<'_>,
        reference: Option<&mut ReferenceContext>,
        forced: impl FnOnce() -> HtsResult<bool>,
    ) -> HtsResult<ActivityProfileState> {
        self.genotypers
            .dispatchActivity(
                self.ploidyRegions,
                locusPileup.getLocation().clone(),
                forced,
                locusPileup.elements.is_empty(),
                |model, locus| {
                    let mut elements = Vec::with_capacity(locusPileup.elements.len());
                    for row in locusPileup.elements {
                        let details = row.read.as_ref().ok_or_else(|| {
                            ConfidenceError::Failure(Failure(3, "Missing activity read".into()))
                        })?;
                        let read = details.activity.as_deref().ok_or_else(|| {
                            ConfidenceError::Failure(Failure(3, "Missing activity CIGAR".into()))
                        })?;
                        elements.push(
                            read.atReferenceOffset(
                                row.offset,
                                locus.getStart().wrapping_sub(details.start),
                            )
                            .map_err(ConfidenceError::Failure)?,
                        );
                    }
                    let mut base = None;
                    let mut reference = reference;
                    model.isActiveWithAnnotations(
                        self.referenceConfidenceModel,
                        locus,
                        false,
                        Some(&ReadPileup::new(&elements)),
                        self.assumedSingleSample,
                        self.minBaseQualityScore,
                        self.activeRegionAltMultiplier,
                        &mut |msg| (self.warn)(msg),
                        |span, _| {
                            if let Some(b) = base {
                                return Ok(b);
                            }
                            let reader = reference.as_deref_mut().ok_or_else(|| {
                                Failure(3, "java.lang.NullPointerException".into())
                            })?;
                            let b = reader.getBaseForInterval(
                                span.getContig(),
                                span.getStart(),
                                span.getEnd(),
                            )?;
                            base = Some(b);
                            Ok(b)
                        },
                    )
                },
            )
            .map_err(activityFailure)
    }
}

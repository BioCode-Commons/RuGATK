//! Joint fitting and posterior-based smoothing of copy-number segments.
#![allow(non_snake_case)]
use crate::{
    allele_fraction_modeller::AlleleFractionModeller,
    allele_fraction_parameter::AlleleFractionParameter,
    allele_fraction_prior::AlleleFractionPrior,
    allelic_count_collection::AllelicCountCollection,
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio::CopyRatio,
    copy_ratio_collection::CopyRatioCollection,
    copy_ratio_modeller::CopyRatioModeller,
    copy_ratio_parameter::CopyRatioParameter,
    failure::HtsResult,
    gatk_tool_native::sequences,
    locatable_metadata::LocatableMetadata,
    modeled_segment::{ModeledSegment, SimplePosteriorSummary},
    modeled_segment_collection::ModeledSegmentCollection,
    parameter_decile_collection::ParameterDecileCollection,
    sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
    simple_interval::SimpleInterval,
    simple_interval_collection::SimpleIntervalCollection,
};
use ruhtsjdk::htsjdk::samtools::util::{Interval, OverlapDetector};

// Each fit starts both chains afresh. Only the parameter tables and the
// modeled segments are used after fitting; the chain histories can be freed.
struct FittedParameters {
    copyRatio: ParameterDecileCollection<CopyRatioParameter>,
    alleleFraction: ParameterDecileCollection<AlleleFractionParameter>,
}

pub struct MultidimensionalModeller<'a> {
    denoisedCopyRatios: &'a CopyRatioCollection,
    copyRatioMidpointOverlapDetector: OverlapDetector<CopyRatio>,
    allelicCounts: &'a AllelicCountCollection,
    allelicCountOverlapDetector: OverlapDetector<usize>,
    alleleFractionPrior: AlleleFractionPrior,
    currentSegments: SimpleIntervalCollection,
    modeledSegments: Vec<ModeledSegment>,
    fitted: Option<FittedParameters>,
    numSamplesCopyRatio: i32,
    numBurnInCopyRatio: i32,
    numSamplesAlleleFraction: i32,
    numBurnInAlleleFraction: i32,
}

impl<'a> MultidimensionalModeller<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        segments: &SimpleIntervalCollection,
        denoisedCopyRatios: &'a CopyRatioCollection,
        allelicCounts: &'a AllelicCountCollection,
        alleleFractionPrior: AlleleFractionPrior,
        numSamplesCopyRatio: i32,
        numBurnInCopyRatio: i32,
        numSamplesAlleleFraction: i32,
        numBurnInAlleleFraction: i32,
    ) -> HtsResult<Self> {
        for (kind, n, burn) in [
            ("copy-ratio", numSamplesCopyRatio, numBurnInCopyRatio),
            (
                "allele-fraction",
                numSamplesAlleleFraction,
                numBurnInAlleleFraction,
            ),
        ] {
            if burn < 0 {
                return Err(illegalArgument(format!(
                    "Number of burn-in {kind} samples must be non-negative."
                )));
            }
            if burn >= n {
                return Err(illegalArgument(format!("Number of {kind} samples must be greater than number of burn-in {kind} samples.")));
            }
        }
        if denoisedCopyRatios.getMetadata() != allelicCounts.getMetadata() {
            return Err(illegalArgument("Metadata do not match."));
        }
        let dictionaries = [
            sequences(segments.getMetadata().getSequenceDictionary())?,
            sequences(denoisedCopyRatios.getMetadata().getSequenceDictionary())?,
            sequences(allelicCounts.getMetadata().getSequenceDictionary())?,
        ];
        if crate::command_line_program_native::warnEnabled()
            && dictionaries.windows(2).any(|v| {
                compareDictionaries(&v[0], &v[1], true)
                    != SequenceDictionaryCompatibility::IDENTICAL
            })
        {
            eprintln!("WARN  CopyNumberArgumentValidationUtils - Sequence dictionaries do not match across all inputs.");
        }
        if segments.size() == 0 {
            return Err(illegalArgument("Number of segments must be positive."));
        }
        let mut model = Self {
            denoisedCopyRatios,
            copyRatioMidpointOverlapDetector: denoisedCopyRatios.getMidpointOverlapDetector()?,
            allelicCounts,
            allelicCountOverlapDetector: allelicCounts.getOverlapDetector()?,
            alleleFractionPrior,
            currentSegments: segments.clone(),
            modeledSegments: Vec::new(),
            fitted: None,
            numSamplesCopyRatio,
            numBurnInCopyRatio,
            numSamplesAlleleFraction,
            numBurnInAlleleFraction,
        };
        model.fitModel()?;
        Ok(model)
    }

    pub fn getModeledSegments(&self) -> HtsResult<ModeledSegmentCollection> {
        ModeledSegmentCollection::new(
            self.denoisedCopyRatios.getMetadata().clone(),
            self.modeledSegments.clone(),
        )
    }

    fn fitModel(&mut self) -> HtsResult<()> {
        let mut cr = CopyRatioModeller::new(self.denoisedCopyRatios, &self.currentSegments)?;
        cr.fitMCMC(self.numSamplesCopyRatio, self.numBurnInCopyRatio)?;
        let mut af = AlleleFractionModeller::new(
            self.allelicCounts,
            &self.currentSegments,
            self.alleleFractionPrior,
        )?;
        af.fitMCMC(self.numSamplesAlleleFraction, self.numBurnInAlleleFraction)?;
        let crSummaries = cr.getSegmentMeansPosteriorSummaries()?;
        let afSummaries = af.getMinorAlleleFractionsPosteriorSummaries()?;
        let mut modeled = Vec::with_capacity(self.currentSegments.size());
        for ((segment, mean), fraction) in self
            .currentSegments
            .getRecords()
            .iter()
            .zip(crSummaries)
            .zip(afSummaries)
        {
            let region = Interval::new(segment.getContig(), segment.getStart(), segment.getEnd());
            let ncr = self
                .copyRatioMidpointOverlapDetector
                .getOverlaps(&region)
                .len();
            let naf = self.allelicCountOverlapDetector.getOverlaps(&region).len();
            modeled.push(ModeledSegment::new(
                segment.clone(),
                ncr as i32,
                naf as i32,
                mean,
                fraction,
            )?);
        }
        self.modeledSegments = modeled;
        self.fitted = Some(FittedParameters {
            copyRatio: cr.getGlobalParameterDeciles()?,
            alleleFraction: af.getGlobalParameterDeciles()?,
        });
        Ok(())
    }

    pub fn smoothSegments(
        &mut self,
        maxNumSmoothingIterations: i32,
        numSmoothingIterationsPerFit: i32,
        smoothingCredibleIntervalThresholdCopyRatio: f64,
        smoothingCredibleIntervalThresholdAlleleFraction: f64,
    ) -> HtsResult<()> {
        if maxNumSmoothingIterations < 0 {
            return Err(illegalArgument(
                "The maximum number of smoothing iterations must be non-negative.",
            ));
        }
        // 4.7 checks the copy-ratio threshold here despite the wording.
        if !(smoothingCredibleIntervalThresholdCopyRatio >= 0.0) {
            return Err(illegalArgument(
                "The number of smoothing iterations per fit must be non-negative.",
            ));
        }
        if !(smoothingCredibleIntervalThresholdAlleleFraction >= 0.0) {
            return Err(illegalArgument("The allele-fraction credible-interval threshold for segmentation smoothing must be non-negative."));
        }
        for i in 1..=maxNumSmoothingIterations {
            let previous = self.modeledSegments.len();
            let refit = numSmoothingIterationsPerFit > 0 && i % numSmoothingIterationsPerFit == 0;
            self.performSmoothingIteration(
                smoothingCredibleIntervalThresholdCopyRatio,
                smoothingCredibleIntervalThresholdAlleleFraction,
                refit,
            )?;
            if self.modeledSegments.len() == previous {
                break;
            }
        }
        self.ensureModelIsFit()
    }

    fn performSmoothingIteration(
        &mut self,
        meanThreshold: f64,
        fractionThreshold: f64,
        doModelFit: bool,
    ) -> HtsResult<()> {
        let merged = SimilarSegmentUtils::mergeSimilarSegments(
            &self.modeledSegments,
            meanThreshold,
            fractionThreshold,
        )?;
        self.currentSegments = SimpleIntervalCollection::new(
            self.denoisedCopyRatios.getMetadata(),
            merged.iter().map(|s| s.getInterval().clone()).collect(),
        )?;
        self.fitted = None;
        if doModelFit {
            self.fitModel()?;
        } else {
            self.modeledSegments = merged;
        }
        Ok(())
    }

    pub fn writeModelParameterFiles(
        &mut self,
        copyRatioParameterFile: &std::path::Path,
        alleleFractionParameterFile: &std::path::Path,
    ) -> HtsResult<()> {
        self.ensureModelIsFit()?;
        let fit = self.fitted.as_ref().expect("model fit completed");
        fit.copyRatio.write(copyRatioParameterFile)?;
        fit.alleleFraction.write(alleleFractionParameterFile)
    }

    fn ensureModelIsFit(&mut self) -> HtsResult<()> {
        if self.fitted.is_none() {
            self.fitModel()?;
        }
        Ok(())
    }
}

struct SimilarSegmentUtils;

impl SimilarSegmentUtils {
    fn mergeSimilarSegments(
        segments: &[ModeledSegment],
        mean: f64,
        fraction: f64,
    ) -> HtsResult<Vec<ModeledSegment>> {
        // The cursor stays on a newly merged segment. It never revisits the
        // preceding segment until the next full smoothing iteration.
        let mut result: Vec<ModeledSegment> = Vec::with_capacity(segments.len());
        for next in segments {
            if let Some(last) = result.last_mut() {
                if last.getContig() == next.getContig()
                    && Self::areSimilar(last, next, mean, fraction)
                {
                    *last = Self::merge(last, next)?;
                    continue;
                }
            }
            result.push(next.clone());
        }
        Ok(result)
    }

    fn similarSummaries(
        a: &SimplePosteriorSummary,
        b: &SimplePosteriorSummary,
        threshold: f64,
    ) -> bool {
        if a.getDecile50().is_nan() || b.getDecile50().is_nan() {
            return true;
        }
        let difference = (a.getDecile50() - b.getDecile50()).abs();
        difference < threshold * (a.getDecile90() - a.getDecile10())
            || difference < threshold * (b.getDecile90() - b.getDecile10())
    }

    fn areSimilar(a: &ModeledSegment, b: &ModeledSegment, mean: f64, fraction: f64) -> bool {
        Self::similarSummaries(
            a.getLog2CopyRatioSimplePosteriorSummary(),
            b.getLog2CopyRatioSimplePosteriorSummary(),
            mean,
        ) && Self::similarSummaries(
            a.getMinorAlleleFractionSimplePosteriorSummary(),
            b.getMinorAlleleFractionSimplePosteriorSummary(),
            fraction,
        )
    }

    fn mergeSummaries(
        a: &SimplePosteriorSummary,
        b: &SimplePosteriorSummary,
    ) -> SimplePosteriorSummary {
        if b.getDecile50().is_nan() {
            return a.clone();
        }
        if a.getDecile50().is_nan() {
            return b.clone();
        }
        let s1 = (a.getDecile90() - a.getDecile10()) / 2.0;
        let s2 = (b.getDecile90() - b.getDecile10()) / 2.0;
        let variance = 1.0 / (1.0 / (s1 * s1) + 1.0 / (s2 * s2));
        let mean = (a.getDecile50() / (s1 * s1) + b.getDecile50() / (s2 * s2)) * variance;
        let std = variance.sqrt();
        // This is the constructor argument order in the original merge,
        // including its placement of the mean in the decile10 field.
        SimplePosteriorSummary::new(mean, mean - std, mean + std)
    }

    fn merge(a: &ModeledSegment, b: &ModeledSegment) -> HtsResult<ModeledSegment> {
        ModeledSegment::new(
            Self::mergeSegments(a.getInterval(), b.getInterval())?,
            a.getNumPointsCopyRatio()
                .wrapping_add(b.getNumPointsCopyRatio()),
            a.getNumPointsAlleleFraction()
                .wrapping_add(b.getNumPointsAlleleFraction()),
            Self::mergeSummaries(
                a.getLog2CopyRatioSimplePosteriorSummary(),
                b.getLog2CopyRatioSimplePosteriorSummary(),
            ),
            Self::mergeSummaries(
                a.getMinorAlleleFractionSimplePosteriorSummary(),
                b.getMinorAlleleFractionSimplePosteriorSummary(),
            ),
        )
    }

    fn mergeSegments(a: &SimpleInterval, b: &SimpleInterval) -> HtsResult<SimpleInterval> {
        if a.getContig() != b.getContig() {
            return Err(illegalArgument(format!(
                "Cannot join segments {a} and {b} on different chromosomes."
            )));
        }
        SimpleInterval::new(
            Some(a.getContig()),
            a.getStart().min(b.getStart()),
            a.getEnd().max(b.getEnd()),
        )
        .map_err(illegalArgument)
    }
}

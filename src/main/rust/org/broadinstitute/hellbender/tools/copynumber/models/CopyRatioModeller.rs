//! Copy-ratio posterior sampling and summary statistics.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_sample_metadata::SampleMetadata,
    copy_ratio_collection::CopyRatioCollection,
    copy_ratio_parameter::CopyRatioParameter::{self, *},
    copy_ratio_samplers::{
        OutlierIndicatorsSampler, OutlierProbabilitySampler, SegmentMeansSampler, VarianceSampler,
    },
    copy_ratio_segmented_data::CopyRatioSegmentedData,
    copy_ratio_state::{CopyRatioState, OutlierIndicators, SegmentMeans},
    decile_collection::DecileCollection,
    failure::{Failure, HtsResult},
    gibbs_sampler::GibbsSampler,
    locatable_metadata::LocatableMetadata,
    modeled_segment::SimplePosteriorSummary,
    parameter_decile_collection::ParameterDecileCollection,
    parameterized_model::{GibbsBuilder, ParameterizedModel},
    simple_interval_collection::SimpleIntervalCollection,
    simple_sample_metadata::SimpleSampleMetadata,
};
use commons_math::special::natural_log;

pub const LOG2_COPY_RATIO_MIN: f64 = -50.0;
pub const LOG2_COPY_RATIO_MAX: f64 = 10.0;
const LOG2_COPY_RATIO_RANGE: f64 = LOG2_COPY_RATIO_MAX - LOG2_COPY_RATIO_MIN;
const VARIANCE_MIN: f64 = 1e-6;
const OUTLIER_PROBABILITY_INITIAL: f64 = 0.05;
const OUTLIER_PROBABILITY_PRIOR_ALPHA: f64 = 5.0;
const OUTLIER_PROBABILITY_PRIOR_BETA: f64 = 95.0;

pub struct CopyRatioModeller<'a> {
    metadata: SimpleSampleMetadata,
    model: ParameterizedModel<CopyRatioParameter, CopyRatioState, CopyRatioSegmentedData<'a>>,
    varianceSamples: Vec<f64>,
    outlierProbabilitySamples: Vec<f64>,
    segmentMeansSamples: Vec<SegmentMeans>,
}

impl<'a> CopyRatioModeller<'a> {
    pub fn new(
        copyRatios: &'a CopyRatioCollection,
        segments: &'a SimpleIntervalCollection,
    ) -> HtsResult<Self> {
        if !copyRatios
            .getMetadata()
            .getSequenceDictionary()
            .equals(segments.getMetadata().getSequenceDictionary())
        {
            return Err(illegalArgument(
                "Metadata of the copy ratios and the segments do not match.",
            ));
        }
        if segments.size() == 0 {
            return Err(illegalArgument(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        let metadata = SimpleSampleMetadata::new(copyRatios.getMetadata().getSampleName())?;
        let data = CopyRatioSegmentedData::new(copyRatios, segments)?;
        let range = data.getMaxLog2CopyRatioValue() - data.getMinLog2CopyRatioValue();
        let dataRange = if range.is_nan() {
            LOG2_COPY_RATIO_RANGE
        } else {
            range
        };
        let varianceEstimate = data.estimateVariance().max(VARIANCE_MIN);
        let varianceSliceSamplingWidth = 2.0 * varianceEstimate;
        let varianceMax = (10.0 * varianceEstimate).max(dataRange * dataRange);
        let meanSliceSamplingWidth =
            (varianceEstimate * data.getNumSegments() as f64 / data.getNumPoints() as f64).sqrt();
        let mut segmentMeans = data.estimateSegmentMeans();
        for mean in &mut segmentMeans.0 {
            *mean = mean.clamp(LOG2_COPY_RATIO_MIN, LOG2_COPY_RATIO_MAX);
        }
        let outlierUniformLogLikelihood = -natural_log(dataRange);
        let initialState = CopyRatioState::new(
            varianceEstimate,
            OUTLIER_PROBABILITY_INITIAL,
            segmentMeans,
            OutlierIndicators::new(&vec![false; data.getNumPoints()]),
        )?;
        let model = GibbsBuilder::new(initialState, data)
            .addParameterSampler(
                VARIANCE,
                VarianceSampler::new(VARIANCE_MIN, varianceMax, varianceSliceSamplingWidth),
            )?
            .addParameterSampler(
                OUTLIER_PROBABILITY,
                OutlierProbabilitySampler::new(
                    OUTLIER_PROBABILITY_PRIOR_ALPHA,
                    OUTLIER_PROBABILITY_PRIOR_BETA,
                ),
            )?
            .addParameterSampler(
                SEGMENT_MEANS,
                SegmentMeansSampler::new(
                    LOG2_COPY_RATIO_MIN,
                    LOG2_COPY_RATIO_MAX,
                    meanSliceSamplingWidth,
                ),
            )?
            .addParameterSampler(
                OUTLIER_INDICATORS,
                OutlierIndicatorsSampler::new(outlierUniformLogLikelihood),
            )?
            .build()?;
        Ok(Self {
            metadata,
            model,
            varianceSamples: Vec::new(),
            outlierProbabilitySamples: Vec::new(),
            segmentMeansSamples: Vec::new(),
        })
    }

    pub fn fitMCMC(&mut self, numSamples: i32, numBurnIn: i32) -> HtsResult<()> {
        if numBurnIn < 0 {
            return Err(illegalArgument(
                "Number of burn-in samples must be non-negative.",
            ));
        }
        if numBurnIn >= numSamples {
            return Err(illegalArgument(
                "Number of samples must be greater than number of burn-in samples.",
            ));
        }
        let mut sampler = GibbsSampler::new(numSamples, &mut self.model)?;
        sampler.runMCMC()?;
        self.varianceSamples
            .extend(sampler.getSamples::<f64>(VARIANCE, numBurnIn)?);
        self.outlierProbabilitySamples
            .extend(sampler.getSamples::<f64>(OUTLIER_PROBABILITY, numBurnIn)?);
        self.segmentMeansSamples
            .extend(sampler.getSamples::<SegmentMeans>(SEGMENT_MEANS, numBurnIn)?);
        Ok(())
    }

    pub fn getVarianceSamples(&self) -> &[f64] {
        &self.varianceSamples
    }
    pub fn getOutlierProbabilitySamples(&self) -> &[f64] {
        &self.outlierProbabilitySamples
    }
    pub fn getSegmentMeansSamples(&self) -> &[SegmentMeans] {
        &self.segmentMeansSamples
    }

    pub fn getSegmentMeansPosteriorSummaries(&self) -> HtsResult<Vec<SimplePosteriorSummary>> {
        let first = self.segmentMeansSamples.first().ok_or_else(|| Failure(3,
            "java.lang.IllegalStateException: Attempted to get posterior summaries for segment means before MCMC was performed.".into()))?;
        let mut draws = Vec::with_capacity(self.segmentMeansSamples.len());
        (0..first.0.len())
            .map(|i| {
                draws.clear();
                draws.extend(self.segmentMeansSamples.iter().map(|x| x.0[i]));
                SimplePosteriorSummary::fromSamples(&draws)
            })
            .collect()
    }

    pub fn getGlobalParameterDeciles(
        &self,
    ) -> HtsResult<ParameterDecileCollection<CopyRatioParameter>> {
        if self.varianceSamples.is_empty() {
            return Err(Failure(3, "java.lang.IllegalStateException: Attempted to get posterior summaries for global parameters before MCMC was performed.".into()));
        }
        ParameterDecileCollection::new(
            self.metadata.clone(),
            vec![
                (VARIANCE, DecileCollection::new(&self.varianceSamples)?),
                (
                    OUTLIER_PROBABILITY,
                    DecileCollection::new(&self.outlierProbabilitySamples)?,
                ),
            ],
        )
    }
}

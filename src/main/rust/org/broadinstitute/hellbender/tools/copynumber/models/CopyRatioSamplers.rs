//! Conditional draws for the copy-ratio model.
#![allow(non_snake_case)]
use crate::{
    abstract_slice_sampler::AbstractSliceSampler,
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio_parameter::CopyRatioParameter,
    copy_ratio_segmented_data::CopyRatioSegmentedData,
    copy_ratio_state::{CopyRatioState, OutlierIndicators, SegmentMeans},
    failure::HtsResult,
    function_cache::FunctionCache,
    minibatch_slice_sampler::MinibatchSliceSampler,
    natural_log_utils_native::logSumLog,
    parameter_sampler::ParameterSampler,
};
use commons_math::{
    distribution::inverse_beta_35,
    special::{fast_exp_35 as fast_exp, fast_log_35 as fast_log, natural_log},
};
use rupicard_jdk::java::util::random::Random;
use std::cell::RefCell;

const GLOBAL_MINIBATCH_SIZE: i32 = 1000;
const SEGMENT_MINIBATCH_SIZE: i32 = 100;
const APPROX_THRESHOLD: f64 = 0.1;
type DoubleCache = FunctionCache<u64, fn(&u64) -> f64>;
thread_local! {
    static LOG_CACHE: RefCell<DoubleCache> = RefCell::new(DoubleCache::new(|k| fast_log(f64::from_bits(*k))));
}

fn normalTerm(quantity: f64, mean: f64, variance: f64) -> f64 {
    (quantity - mean) * (quantity - mean) / (2.0 * variance)
}

pub struct VarianceSampler {
    varianceMin: f64,
    varianceMax: f64,
    varianceSliceSamplingWidth: f64,
}

impl VarianceSampler {
    pub fn new(varianceMin: f64, varianceMax: f64, varianceSliceSamplingWidth: f64) -> Self {
        Self {
            varianceMin,
            varianceMax,
            varianceSliceSamplingWidth,
        }
    }
}

impl ParameterSampler<f64, CopyRatioParameter, CopyRatioState, CopyRatioSegmentedData<'_>>
    for VarianceSampler
{
    fn sample(
        &self,
        rng: &mut Random,
        state: &CopyRatioState,
        data: &CopyRatioSegmentedData<'_>,
    ) -> HtsResult<f64> {
        let nonOutliers: Vec<_> = data
            .getIndexedCopyRatios()
            .iter()
            .filter(|icr| !state.outlierIndicator(icr.getIndex()))
            .collect();
        MinibatchSliceSampler::new(
            &nonOutliers,
            |_| 0.0,
            |icr, variance| {
                let log =
                    LOG_CACHE.with_borrow_mut(|cache| cache.computeIfAbsent(variance.to_bits()));
                Ok(-0.5 * log
                    - normalTerm(
                        icr.getLog2CopyRatioValue(),
                        state.segmentMean(icr.getSegmentIndex()),
                        variance,
                    ))
            },
            self.varianceMin,
            self.varianceMax,
            self.varianceSliceSamplingWidth,
            GLOBAL_MINIBATCH_SIZE,
            APPROX_THRESHOLD,
        )?
        .sample(rng, state.variance())
    }
}

pub struct OutlierProbabilitySampler {
    outlierProbabilityPriorAlpha: f64,
    outlierProbabilityPriorBeta: f64,
}

impl OutlierProbabilitySampler {
    pub fn new(outlierProbabilityPriorAlpha: f64, outlierProbabilityPriorBeta: f64) -> Self {
        Self {
            outlierProbabilityPriorAlpha,
            outlierProbabilityPriorBeta,
        }
    }
}

impl ParameterSampler<f64, CopyRatioParameter, CopyRatioState, CopyRatioSegmentedData<'_>>
    for OutlierProbabilitySampler
{
    fn sample(
        &self,
        rng: &mut Random,
        state: &CopyRatioState,
        data: &CopyRatioSegmentedData<'_>,
    ) -> HtsResult<f64> {
        let n = data.getNumPoints();
        let outliers = (0..n).filter(|&i| state.outlierIndicator(i)).count() as f64;
        let a = self.outlierProbabilityPriorAlpha + outliers;
        let b = self.outlierProbabilityPriorBeta + n as f64 - outliers;
        if a != f64::from(a as u32) || b != f64::from(b as u32) {
            return Err(illegalArgument(
                "The outlier probability sampler requires integer posterior shapes.",
            ));
        }
        inverse_beta_35(rng.nextDouble(), a as u32, b as u32).map_err(illegalArgument)
    }
}

pub struct SegmentMeansSampler {
    meanMin: f64,
    meanMax: f64,
    meanSliceSamplingWidth: f64,
}

impl SegmentMeansSampler {
    pub fn new(meanMin: f64, meanMax: f64, meanSliceSamplingWidth: f64) -> Self {
        Self {
            meanMin,
            meanMax,
            meanSliceSamplingWidth,
        }
    }
}

impl ParameterSampler<SegmentMeans, CopyRatioParameter, CopyRatioState, CopyRatioSegmentedData<'_>>
    for SegmentMeansSampler
{
    fn sample(
        &self,
        rng: &mut Random,
        state: &CopyRatioState,
        data: &CopyRatioSegmentedData<'_>,
    ) -> HtsResult<SegmentMeans> {
        let mut means = Vec::with_capacity(data.getNumSegments());
        for i in 0..data.getNumSegments() {
            let counts = data.getIndexedCopyRatiosInSegment(i);
            let mean = if counts.is_empty() {
                f64::NAN
            } else {
                MinibatchSliceSampler::new(
                    counts,
                    |_| 0.0,
                    |icr, mean| {
                        Ok(if state.outlierIndicator(icr.getIndex()) {
                            0.0
                        } else {
                            -normalTerm(icr.getLog2CopyRatioValue(), mean, state.variance())
                        })
                    },
                    self.meanMin,
                    self.meanMax,
                    self.meanSliceSamplingWidth,
                    SEGMENT_MINIBATCH_SIZE,
                    APPROX_THRESHOLD,
                )?
                .sample(rng, state.segmentMean(i))?
            };
            means.push(mean);
        }
        Ok(SegmentMeans(means))
    }
}

pub struct OutlierIndicatorsSampler {
    outlierUniformLogLikelihood: f64,
}

impl OutlierIndicatorsSampler {
    pub fn new(outlierUniformLogLikelihood: f64) -> Self {
        Self {
            outlierUniformLogLikelihood,
        }
    }
}

impl
    ParameterSampler<
        OutlierIndicators,
        CopyRatioParameter,
        CopyRatioState,
        CopyRatioSegmentedData<'_>,
    > for OutlierIndicatorsSampler
{
    fn sample(
        &self,
        rng: &mut Random,
        state: &CopyRatioState,
        data: &CopyRatioSegmentedData<'_>,
    ) -> HtsResult<OutlierIndicators> {
        let outlier = natural_log(state.outlierProbability()) + self.outlierUniformLogLikelihood;
        let prefactor = natural_log(
            (1.0 - state.outlierProbability()) / (std::f64::consts::TAU * state.variance()).sqrt(),
        );
        let mut indicators = Vec::with_capacity(data.getNumPoints());
        for i in 0..data.getNumSegments() {
            for ratio in data.getIndexedCopyRatiosInSegment(i) {
                let other = prefactor
                    - normalTerm(
                        ratio.getLog2CopyRatioValue(),
                        state.segmentMean(i),
                        state.variance(),
                    );
                let conditionalProbability = fast_exp(outlier - logSumLog(outlier, other));
                indicators.push(rng.nextDouble() < conditionalProbability);
            }
        }
        Ok(OutlierIndicators::new(&indicators))
    }
}

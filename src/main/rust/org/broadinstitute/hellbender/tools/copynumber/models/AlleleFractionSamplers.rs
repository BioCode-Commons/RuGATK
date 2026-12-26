//! Parameter-specific conditional draws for the allele-fraction model.
#![allow(non_snake_case)]
use crate::{
    abstract_slice_sampler::AbstractSliceSampler,
    allele_fraction_global_parameters::AlleleFractionGlobalParameters,
    allele_fraction_likelihoods::hetLogLikelihood,
    allele_fraction_parameter::AlleleFractionParameter,
    allele_fraction_prior::AlleleFractionPrior,
    allele_fraction_segmented_data::AlleleFractionSegmentedData,
    allele_fraction_state::{AlleleFractionState, MinorFractions},
    failure::HtsResult,
    minibatch_slice_sampler::MinibatchSliceSampler,
    parameter_sampler::ParameterSampler,
};
use commons_math::distribution::beta_log_density_unit_second_shape;
use rupicard_jdk::java::util::random::Random;

const GLOBAL_MINIBATCH_SIZE: i32 = 1000;
const SEGMENT_MINIBATCH_SIZE: i32 = 10;
const APPROX_THRESHOLD: f64 = 0.1;

fn sampleGlobal(
    rng: &mut Random,
    state: &AlleleFractionState,
    data: &AlleleFractionSegmentedData<'_>,
    bounds: (f64, f64),
    width: f64,
    initial: f64,
    replace: fn(&AlleleFractionGlobalParameters, f64) -> AlleleFractionGlobalParameters,
) -> HtsResult<f64> {
    let parameters = state.globalParameters();
    MinibatchSliceSampler::new(
        data.getIndexedAllelicCounts(),
        |_| 0.0,
        |iac, x| {
            hetLogLikelihood(
                &replace(&parameters, x),
                state.segmentMinorFraction(iac.getSegmentIndex()),
                iac,
            )
        },
        bounds.0,
        bounds.1,
        width,
        GLOBAL_MINIBATCH_SIZE,
        APPROX_THRESHOLD,
    )?
    .sample(rng, initial)
}

pub struct MeanBiasSampler {
    maxMeanBias: f64,
    meanBiasSliceSamplingWidth: f64,
}

impl MeanBiasSampler {
    pub fn new(maxMeanBias: f64, meanBiasSliceSamplingWidth: f64) -> Self {
        Self {
            maxMeanBias,
            meanBiasSliceSamplingWidth,
        }
    }
}

impl
    ParameterSampler<
        f64,
        AlleleFractionParameter,
        AlleleFractionState,
        AlleleFractionSegmentedData<'_>,
    > for MeanBiasSampler
{
    fn sample(
        &self,
        rng: &mut Random,
        state: &AlleleFractionState,
        data: &AlleleFractionSegmentedData<'_>,
    ) -> HtsResult<f64> {
        sampleGlobal(
            rng,
            state,
            data,
            (0.0, self.maxMeanBias),
            self.meanBiasSliceSamplingWidth,
            state.meanBias(),
            AlleleFractionGlobalParameters::copyWithNewMeanBias,
        )
    }
}

pub struct BiasVarianceSampler {
    maxBiasVariance: f64,
    biasVarianceSliceSamplingWidth: f64,
}

impl BiasVarianceSampler {
    pub fn new(maxBiasVariance: f64, biasVarianceSliceSamplingWidth: f64) -> Self {
        Self {
            maxBiasVariance,
            biasVarianceSliceSamplingWidth,
        }
    }
}

impl
    ParameterSampler<
        f64,
        AlleleFractionParameter,
        AlleleFractionState,
        AlleleFractionSegmentedData<'_>,
    > for BiasVarianceSampler
{
    fn sample(
        &self,
        rng: &mut Random,
        state: &AlleleFractionState,
        data: &AlleleFractionSegmentedData<'_>,
    ) -> HtsResult<f64> {
        sampleGlobal(
            rng,
            state,
            data,
            (1e-10, self.maxBiasVariance),
            self.biasVarianceSliceSamplingWidth,
            state.biasVariance(),
            AlleleFractionGlobalParameters::copyWithNewBiasVariance,
        )
    }
}

pub struct OutlierProbabilitySampler {
    maxOutlierProbability: f64,
    outlierProbabilitySliceSamplingWidth: f64,
}

impl OutlierProbabilitySampler {
    pub fn new(maxOutlierProbability: f64, outlierProbabilitySliceSamplingWidth: f64) -> Self {
        Self {
            maxOutlierProbability,
            outlierProbabilitySliceSamplingWidth,
        }
    }
}

impl
    ParameterSampler<
        f64,
        AlleleFractionParameter,
        AlleleFractionState,
        AlleleFractionSegmentedData<'_>,
    > for OutlierProbabilitySampler
{
    fn sample(
        &self,
        rng: &mut Random,
        state: &AlleleFractionState,
        data: &AlleleFractionSegmentedData<'_>,
    ) -> HtsResult<f64> {
        sampleGlobal(
            rng,
            state,
            data,
            (0.0, self.maxOutlierProbability),
            self.outlierProbabilitySliceSamplingWidth,
            state.outlierProbability(),
            AlleleFractionGlobalParameters::copyWithNewOutlierProbability,
        )
    }
}

pub struct MinorFractionsSampler {
    prior: AlleleFractionPrior,
    sliceSamplingWidths: Vec<f64>,
}

impl MinorFractionsSampler {
    pub fn new(prior: AlleleFractionPrior, sliceSamplingWidths: Vec<f64>) -> Self {
        Self {
            prior,
            sliceSamplingWidths,
        }
    }
}

impl
    ParameterSampler<
        MinorFractions,
        AlleleFractionParameter,
        AlleleFractionState,
        AlleleFractionSegmentedData<'_>,
    > for MinorFractionsSampler
{
    fn sample(
        &self,
        rng: &mut Random,
        state: &AlleleFractionState,
        data: &AlleleFractionSegmentedData<'_>,
    ) -> HtsResult<MinorFractions> {
        let alpha = self.prior.getMinorAlleleFractionPriorAlpha();
        let parameters = state.globalParameters();
        let mut values = MinorFractions::withCapacity(data.getNumSegments());
        for segmentIndex in 0..data.getNumSegments() {
            let counts = data.getIndexedAllelicCountsInSegment(segmentIndex);
            let f = if counts.is_empty() {
                f64::NAN
            } else {
                let mut sampler = MinibatchSliceSampler::new(
                    counts,
                    |f| beta_log_density_unit_second_shape(2.0 * f, alpha),
                    |iac, f| hetLogLikelihood(&parameters, f, iac),
                    0.0,
                    0.5,
                    self.sliceSamplingWidths[segmentIndex],
                    SEGMENT_MINIBATCH_SIZE,
                    APPROX_THRESHOLD,
                )?;
                sampler.sample(rng, state.segmentMinorFraction(segmentIndex))?
            };
            values.0.push(f);
        }
        Ok(values)
    }
}

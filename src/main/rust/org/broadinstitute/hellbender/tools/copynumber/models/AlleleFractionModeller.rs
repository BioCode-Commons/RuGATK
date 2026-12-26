//! Estimate posterior widths, fit the allele-fraction model, and summarize its draws.
#![allow(non_snake_case)]
use crate::{
    allele_fraction_initializer::{
        AlleleFractionInitializer, MAX_REASONABLE_BIAS_VARIANCE, MAX_REASONABLE_MEAN_BIAS,
        MAX_REASONABLE_OUTLIER_PROBABILITY,
    },
    allele_fraction_likelihoods::{logLikelihood, segmentLogLikelihood},
    allele_fraction_parameter::AlleleFractionParameter::{self, *},
    allele_fraction_prior::AlleleFractionPrior,
    allele_fraction_samplers::{
        BiasVarianceSampler, MeanBiasSampler, MinorFractionsSampler, OutlierProbabilitySampler,
    },
    allele_fraction_segmented_data::AlleleFractionSegmentedData,
    allele_fraction_state::{AlleleFractionState, MinorFractions},
    allelic_count_collection::AllelicCountCollection,
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_sample_metadata::SampleMetadata,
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

const MIN_MINOR_FRACTION_SAMPLING_WIDTH: f64 = 1e-3;

pub struct AlleleFractionModeller<'a> {
    metadata: SimpleSampleMetadata,
    model: ParameterizedModel<
        AlleleFractionParameter,
        AlleleFractionState,
        AlleleFractionSegmentedData<'a>,
    >,
    meanBiasSamples: Vec<f64>,
    biasVarianceSamples: Vec<f64>,
    outlierProbabilitySamples: Vec<f64>,
    minorFractionsSamples: Vec<MinorFractions>,
}

impl<'a> AlleleFractionModeller<'a> {
    pub fn new(
        allelicCounts: &'a AllelicCountCollection,
        segments: &'a SimpleIntervalCollection,
        prior: AlleleFractionPrior,
    ) -> HtsResult<Self> {
        if !allelicCounts
            .getMetadata()
            .getSequenceDictionary()
            .equals(segments.getMetadata().getSequenceDictionary())
        {
            return Err(illegalArgument(
                "Metadata of the allelic counts and the segments do not match.",
            ));
        }
        let metadata = SimpleSampleMetadata::new(allelicCounts.getMetadata().getSampleName())?;
        let data = AlleleFractionSegmentedData::new(allelicCounts, segments)?;
        let initialState = AlleleFractionInitializer::new(&data)?.getInitializedState()?;
        let p = initialState.globalParameters();
        let f = initialState.minorFractions();
        let meanWidth = approximatePosteriorWidthAtMode(
            |x| logLikelihood(&p.copyWithNewMeanBias(x), f, &data),
            p.getMeanBias(),
        )?;
        let varianceWidth = approximatePosteriorWidthAtMode(
            |x| logLikelihood(&p.copyWithNewBiasVariance(x), f, &data),
            p.getBiasVariance(),
        )?;
        let outlierWidth = approximatePosteriorWidthAtMode(
            |x| logLikelihood(&p.copyWithNewOutlierProbability(x), f, &data),
            p.getOutlierProbability(),
        )?;
        let mut minorWidths = Vec::with_capacity(data.getNumSegments());
        for segment in 0..data.getNumSegments() {
            let counts = data.getIndexedAllelicCountsInSegment(segment);
            let width = approximatePosteriorWidthAtMode(
                |x| segmentLogLikelihood(&p, x, counts),
                f.0[segment],
            )?;
            minorWidths.push(if width < MIN_MINOR_FRACTION_SAMPLING_WIDTH {
                MIN_MINOR_FRACTION_SAMPLING_WIDTH
            } else {
                width
            });
        }

        let model = GibbsBuilder::new(initialState, data)
            .addParameterSampler(
                MEAN_BIAS,
                MeanBiasSampler::new(MAX_REASONABLE_MEAN_BIAS, meanWidth),
            )?
            .addParameterSampler(
                BIAS_VARIANCE,
                BiasVarianceSampler::new(MAX_REASONABLE_BIAS_VARIANCE, varianceWidth),
            )?
            .addParameterSampler(
                OUTLIER_PROBABILITY,
                OutlierProbabilitySampler::new(MAX_REASONABLE_OUTLIER_PROBABILITY, outlierWidth),
            )?
            .addParameterSampler(
                MINOR_ALLELE_FRACTIONS,
                MinorFractionsSampler::new(prior, minorWidths),
            )?
            .build()?;
        Ok(Self {
            metadata,
            model,
            meanBiasSamples: Vec::new(),
            biasVarianceSamples: Vec::new(),
            outlierProbabilitySamples: Vec::new(),
            minorFractionsSamples: Vec::new(),
        })
    }

    pub fn fitMCMC(&mut self, numSamples: i32, numBurnIn: i32) -> HtsResult<()> {
        let mut sampler = GibbsSampler::new(numSamples, &mut self.model)?;
        sampler.runMCMC()?;
        self.meanBiasSamples
            .extend(sampler.getSamples::<f64>(MEAN_BIAS, numBurnIn)?);
        self.biasVarianceSamples
            .extend(sampler.getSamples::<f64>(BIAS_VARIANCE, numBurnIn)?);
        self.outlierProbabilitySamples
            .extend(sampler.getSamples::<f64>(OUTLIER_PROBABILITY, numBurnIn)?);
        self.minorFractionsSamples
            .extend(sampler.getSamples::<MinorFractions>(MINOR_ALLELE_FRACTIONS, numBurnIn)?);
        Ok(())
    }

    pub fn getMeanBiasSamples(&self) -> &[f64] {
        &self.meanBiasSamples
    }
    pub fn getBiasVarianceSamples(&self) -> &[f64] {
        &self.biasVarianceSamples
    }
    pub fn getOutlierProbabilitySamples(&self) -> &[f64] {
        &self.outlierProbabilitySamples
    }
    pub fn getMinorFractionsSamples(&self) -> &[MinorFractions] {
        &self.minorFractionsSamples
    }

    pub fn getMinorAlleleFractionsPosteriorSummaries(
        &self,
    ) -> HtsResult<Vec<SimplePosteriorSummary>> {
        let first = self.minorFractionsSamples.first().ok_or_else(|| Failure(3,
            "java.lang.IllegalStateException: Attempted to get posterior summaries for minor-allele fractions before MCMC was performed.".into()))?;
        let mut draws = Vec::with_capacity(self.minorFractionsSamples.len());
        (0..first.0.len())
            .map(|i| {
                draws.clear();
                draws.extend(self.minorFractionsSamples.iter().map(|x| x.0[i]));
                SimplePosteriorSummary::fromSamples(&draws)
            })
            .collect()
    }

    pub fn getGlobalParameterDeciles(
        &self,
    ) -> HtsResult<ParameterDecileCollection<AlleleFractionParameter>> {
        if self.meanBiasSamples.is_empty() {
            return Err(Failure(3, "java.lang.IllegalStateException: Attempted to get posterior summaries for global parameters before MCMC was performed.".into()));
        }
        ParameterDecileCollection::new(
            self.metadata.clone(),
            vec![
                (MEAN_BIAS, DecileCollection::new(&self.meanBiasSamples)?),
                (
                    BIAS_VARIANCE,
                    DecileCollection::new(&self.biasVarianceSamples)?,
                ),
                (
                    OUTLIER_PROBABILITY,
                    DecileCollection::new(&self.outlierProbabilitySamples)?,
                ),
            ],
        )
    }
}

fn approximatePosteriorWidthAtMode(
    logPDF: impl Fn(f64) -> HtsResult<f64>,
    mode: f64,
) -> HtsResult<f64> {
    let absMode = mode.abs();
    let epsilon = (absMode / 2.0).min(1e-6);
    let defaultWidth = absMode / 10.0;
    let secondDerivative = (logPDF(mode + epsilon)? - 2.0 * logPDF(mode)?
        + logPDF(mode - epsilon)?)
        / (epsilon * epsilon);
    Ok(if secondDerivative < 0.0 {
        (-1.0 / secondDerivative).sqrt()
    } else {
        defaultWidth
    })
}

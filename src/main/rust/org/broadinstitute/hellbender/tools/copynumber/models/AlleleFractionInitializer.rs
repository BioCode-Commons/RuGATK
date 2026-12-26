//! Coordinate-wise maximum-likelihood initialization of the allele-fraction model.
#![allow(non_snake_case)]
use crate::{
    allele_fraction_global_parameters::AlleleFractionGlobalParameters,
    allele_fraction_likelihoods::{logLikelihood, segmentLogLikelihood},
    allele_fraction_parameter::AlleleFractionParameter,
    allele_fraction_segmented_data::AlleleFractionSegmentedData,
    allele_fraction_state::{AlleleFractionState, MinorFractions},
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_formats_utils::formatDouble,
    failure::HtsResult,
    optimization_utils_native::argmax,
};
use commons_math::{error::MathError, special::regularized_beta_35 as regularized_beta};

const INITIAL_OUTLIER_PROBABILITY: f64 = 0.01;
const INITIAL_MEAN_BIAS: f64 = 1.0;
const INITIAL_BIAS_VARIANCE: f64 = 0.05;
const LOG_LIKELIHOOD_CONVERGENCE_THRESHOLD: f64 = 0.5;
const MAX_ITERATIONS: usize = 50;
pub const MAX_REASONABLE_OUTLIER_PROBABILITY: f64 = 0.15;
pub const MAX_REASONABLE_MEAN_BIAS: f64 = 5.0;
pub const MAX_REASONABLE_BIAS_VARIANCE: f64 = 0.5;
const EPSILON_FOR_NEAR_MAX_WARNING: f64 = 1e-2;
const MAX_MINOR_ALLELE_FRACTION: f64 = 0.5;

pub struct AlleleFractionInitializer<'a> {
    data: &'a AlleleFractionSegmentedData<'a>,
    globalParameters: AlleleFractionGlobalParameters,
    minorFractions: MinorFractions,
}

impl<'a> AlleleFractionInitializer<'a> {
    pub fn new(data: &'a AlleleFractionSegmentedData<'a>) -> HtsResult<Self> {
        let mut state = Self {
            data,
            globalParameters: AlleleFractionGlobalParameters::new(
                INITIAL_MEAN_BIAS,
                INITIAL_BIAS_VARIANCE,
                INITIAL_OUTLIER_PROBABILITY,
            ),
            minorFractions: Self::calculateInitialMinorFractions(data)?,
        };
        let mut next = f64::NEG_INFINITY;
        for _ in 1..MAX_ITERATIONS {
            let previous = next;
            // All three objectives use the previous triple. The updated
            // parameters take effect together before optimizing the segments.
            state.globalParameters = AlleleFractionGlobalParameters::new(
                state.estimateMeanBias()?,
                state.estimateBiasVariance()?,
                state.estimateOutlierProbability()?,
            );
            state.minorFractions = state.estimateMinorFractions()?;
            next = logLikelihood(&state.globalParameters, &state.minorFractions, data)?;
            let improvement = next - previous;
            if improvement.is_nan() || improvement <= LOG_LIKELIHOOD_CONVERGENCE_THRESHOLD {
                break;
            }
        }
        let p = &state.globalParameters;
        for (parameter, value, maximum) in [
            (
                AlleleFractionParameter::MEAN_BIAS,
                p.getMeanBias(),
                MAX_REASONABLE_MEAN_BIAS,
            ),
            (
                AlleleFractionParameter::BIAS_VARIANCE,
                p.getBiasVariance(),
                MAX_REASONABLE_BIAS_VARIANCE,
            ),
            (
                AlleleFractionParameter::OUTLIER_PROBABILITY,
                p.getOutlierProbability(),
                MAX_REASONABLE_OUTLIER_PROBABILITY,
            ),
        ] {
            Self::warnIfNearMax(
                parameter.name(),
                value,
                maximum,
                EPSILON_FOR_NEAR_MAX_WARNING,
            );
        }
        Ok(state)
    }

    fn warnIfNearMax(parameterName: &str, value: f64, maxValue: f64, epsilon: f64) {
        if maxValue - value < epsilon && crate::command_line_program_native::warnEnabled() {
            eprintln!("WARN  AlleleFractionInitializer - The maximum-likelihood estimate for the global parameter {parameterName} ({}) was near its boundary ({}), the model is likely not a good fit to the data!  Consider changing parameters for filtering homozygous sites.",
                formatDouble(value), formatDouble(maxValue));
        }
    }

    pub fn getInitializedState(&self) -> HtsResult<AlleleFractionState> {
        let p = &self.globalParameters;
        AlleleFractionState::new(
            p.getMeanBias(),
            p.getBiasVariance(),
            p.getOutlierProbability(),
            self.minorFractions.clone(),
        )
    }

    pub fn calculateInitialMinorFractions(
        data: &AlleleFractionSegmentedData<'_>,
    ) -> HtsResult<MinorFractions> {
        let mut result = MinorFractions::withCapacity(data.getNumSegments());
        for segmentIndex in 0..data.getNumSegments() {
            let mut minor = 0.0;
            let mut total = 0.0;
            for count in data.getIndexedAllelicCountsInSegment(segmentIndex) {
                let a = count.getAltReadCount();
                let r = count.getRefReadCount();
                let responsibility = if a == i32::MAX || r == i32::MAX {
                    f64::NAN
                } else {
                    match regularized_beta(0.5, a as u32 + 1, r as u32 + 1) {
                        Ok(value) => value,
                        Err(MathError::NoConvergence) => {
                            if a < r {
                                1.0
                            } else {
                                0.0
                            }
                        }
                        Err(e) => return Err(illegalArgument(e)),
                    }
                };
                minor += responsibility * f64::from(a) + (1.0 - responsibility) * f64::from(r);
                total += f64::from(a.wrapping_add(r));
            }
            result.0.push((minor + 1.0) / (total + 2.0));
        }
        Ok(result)
    }

    fn estimateOutlierProbability(&self) -> HtsResult<f64> {
        argmax(
            |x| {
                logLikelihood(
                    &self.globalParameters.copyWithNewOutlierProbability(x),
                    &self.minorFractions,
                    self.data,
                )
            },
            0.0,
            MAX_REASONABLE_OUTLIER_PROBABILITY,
            self.globalParameters.getOutlierProbability(),
        )
    }

    fn estimateMeanBias(&self) -> HtsResult<f64> {
        argmax(
            |x| {
                logLikelihood(
                    &self.globalParameters.copyWithNewMeanBias(x),
                    &self.minorFractions,
                    self.data,
                )
            },
            0.0,
            MAX_REASONABLE_MEAN_BIAS,
            self.globalParameters.getMeanBias(),
        )
    }

    fn estimateBiasVariance(&self) -> HtsResult<f64> {
        argmax(
            |x| {
                logLikelihood(
                    &self.globalParameters.copyWithNewBiasVariance(x),
                    &self.minorFractions,
                    self.data,
                )
            },
            0.0,
            MAX_REASONABLE_BIAS_VARIANCE,
            self.globalParameters.getBiasVariance(),
        )
    }

    fn estimateMinorFraction(&self, segment: usize) -> HtsResult<f64> {
        let counts = self.data.getIndexedAllelicCountsInSegment(segment);
        argmax(
            |f| segmentLogLikelihood(&self.globalParameters, f, counts),
            0.0,
            MAX_MINOR_ALLELE_FRACTION,
            self.minorFractions.0[segment],
        )
    }

    fn estimateMinorFractions(&self) -> HtsResult<MinorFractions> {
        (0..self.data.getNumSegments())
            .map(|i| self.estimateMinorFraction(i))
            .collect::<HtsResult<Vec<_>>>()
            .map(MinorFractions)
    }
}

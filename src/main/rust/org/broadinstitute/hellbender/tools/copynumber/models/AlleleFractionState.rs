#![allow(non_snake_case)]
use crate::{
    allele_fraction_global_parameters::AlleleFractionGlobalParameters,
    allele_fraction_parameter::AlleleFractionParameter::{self, *},
    failure::HtsResult,
    parameter::Parameter,
    parameterized_state::ParameterizedState,
};
use std::ops::{Deref, DerefMut};

#[derive(Clone, Debug)]
pub struct MinorFractions(pub Vec<f64>);

impl MinorFractions {
    pub fn withCapacity(numSegments: usize) -> Self {
        Self(Vec::with_capacity(numSegments))
    }
}

#[derive(Clone)]
pub struct AlleleFractionState(ParameterizedState<AlleleFractionParameter>);

impl AlleleFractionState {
    pub fn new(
        meanBias: f64,
        biasVariance: f64,
        outlierProbability: f64,
        minorFractions: MinorFractions,
    ) -> HtsResult<Self> {
        Ok(Self(ParameterizedState::new(vec![
            Parameter::new(MEAN_BIAS, meanBias),
            Parameter::new(BIAS_VARIANCE, biasVariance),
            Parameter::new(OUTLIER_PROBABILITY, outlierProbability),
            Parameter::new(MINOR_ALLELE_FRACTIONS, minorFractions),
        ])?))
    }
    pub fn meanBias(&self) -> f64 {
        *self.0.get(MEAN_BIAS).expect("mean bias is a double")
    }
    pub fn biasVariance(&self) -> f64 {
        *self
            .0
            .get(BIAS_VARIANCE)
            .expect("bias variance is a double")
    }
    pub fn outlierProbability(&self) -> f64 {
        *self
            .0
            .get(OUTLIER_PROBABILITY)
            .expect("outlier probability is a double")
    }
    pub fn segmentMinorFraction(&self, segment: usize) -> f64 {
        self.minorFractions().0[segment]
    }
    pub fn globalParameters(&self) -> AlleleFractionGlobalParameters {
        AlleleFractionGlobalParameters::new(
            self.meanBias(),
            self.biasVariance(),
            self.outlierProbability(),
        )
    }
    pub fn minorFractions(&self) -> &MinorFractions {
        self.0.get(MINOR_ALLELE_FRACTIONS).expect("minor fractions")
    }
}

impl Deref for AlleleFractionState {
    type Target = ParameterizedState<AlleleFractionParameter>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for AlleleFractionState {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

#![allow(non_snake_case)]
use crate::copy_number_formats_utils::formatDouble;
use std::fmt;

#[derive(Clone, Copy, Debug)]
pub struct AlleleFractionGlobalParameters {
    meanBias: f64,
    biasVariance: f64,
    outlierProbability: f64,
}

impl AlleleFractionGlobalParameters {
    pub fn new(meanBias: f64, biasVariance: f64, outlierProbability: f64) -> Self {
        Self {
            meanBias,
            biasVariance,
            outlierProbability,
        }
    }
    pub fn getMeanBias(&self) -> f64 {
        self.meanBias
    }
    pub fn getBiasVariance(&self) -> f64 {
        self.biasVariance
    }
    pub fn getOutlierProbability(&self) -> f64 {
        self.outlierProbability
    }

    pub fn getAlpha(&self) -> f64 {
        self.meanBias * self.meanBias / self.biasVariance
    }
    pub fn getBeta(&self) -> f64 {
        self.meanBias / self.biasVariance
    }

    pub fn copyWithNewMeanBias(&self, meanBias: f64) -> Self {
        Self { meanBias, ..*self }
    }
    pub fn copyWithNewBiasVariance(&self, biasVariance: f64) -> Self {
        Self {
            biasVariance,
            ..*self
        }
    }
    pub fn copyWithNewOutlierProbability(&self, outlierProbability: f64) -> Self {
        Self {
            outlierProbability,
            ..*self
        }
    }
}

impl fmt::Display for AlleleFractionGlobalParameters {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "AlleleFractionGlobalParameters{{meanBias={}, biasVariance={}, outlierProbability={}}}",
            formatDouble(self.meanBias),
            formatDouble(self.biasVariance),
            formatDouble(self.outlierProbability)
        )
    }
}

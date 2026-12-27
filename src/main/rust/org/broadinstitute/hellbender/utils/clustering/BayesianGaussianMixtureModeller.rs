#![allow(non_snake_case, non_camel_case_types)]
//! GATK 4.7.0.0 has a single private constructor that always throws.
//! Its exception message differs from the two public BGMM entry points.
use crate::{failure::HtsResult, queryname_sam::exception};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InitMethod {
    K_MEANS_PLUS_PLUS,
    RANDOM,
    TEST,
}
pub enum BayesianGaussianMixtureModeller {}
impl BayesianGaussianMixtureModeller {
    #[allow(dead_code, clippy::too_many_arguments)]
    fn new(
        _nComponents: i32,
        _tol: f64,
        _regCovar: f64,
        _maxIter: i32,
        _nInit: i32,
        _initMethod: InitMethod,
        _weightConcentrationPrior: f64,
        _meanPrecisionPrior: f64,
        _meanPrior: Option<&[f64]>,
        _degreesOfFreedomPrior: Option<f64>,
        _covariancePrior: Option<&[Vec<f64>]>,
        _seed: i32,
        _warmStart: bool,
        _verboseInterval: i32,
        _relativeSymmetryThreshold: f64,
        _absolutePositivityThreshold: f64,
        _epsilon: f64,
    ) -> HtsResult<Self> {
        Err(exception(
            "org.apache.commons.lang3.NotImplementedException",
            "BGMM module implemented in separate PR.",
        ))
    }
}

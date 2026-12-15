//! Beta distribution parameters from GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};

pub struct BetaDistributionShape {
    alpha: f64,
    beta: f64,
}
impl BetaDistributionShape {
    pub const FLAT_BETA: Self = Self {
        alpha: 1.,
        beta: 1.,
    };
    pub(crate) fn new(alpha: f64, beta: f64) -> HtsResult<Self> {
        for (name, x) in [("alpha", alpha), ("beta", beta)] {
            if x <= 0.0 || x.is_nan() {
                return Err(Failure(3,format!("java.lang.IllegalArgumentException: {name} must be greater than 0 but got {x}")));
            }
        }
        Ok(Self { alpha, beta })
    }
    pub fn getAlpha(&self) -> f64 {
        self.alpha
    }
    pub fn getBeta(&self) -> f64 {
        self.beta
    }
}

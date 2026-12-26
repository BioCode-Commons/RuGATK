#![allow(non_snake_case)]
use crate::{copy_number_argument_validation_utils::illegalArgument, failure::HtsResult};

#[derive(Clone, Copy, Debug)]
pub struct AlleleFractionPrior {
    minorAlleleFractionPriorAlpha: f64,
}

impl AlleleFractionPrior {
    pub fn new(minorAlleleFractionPriorAlpha: f64) -> HtsResult<Self> {
        if !(minorAlleleFractionPriorAlpha >= 1.0) {
            return Err(illegalArgument("Alpha hyperparameter for the 4-parameter beta-distribution prior on segment minor-allele fraction must be greater than or equal to one."));
        }
        Ok(Self {
            minorAlleleFractionPriorAlpha,
        })
    }

    pub fn getMinorAlleleFractionPriorAlpha(&self) -> f64 {
        self.minorAlleleFractionPriorAlpha
    }
}

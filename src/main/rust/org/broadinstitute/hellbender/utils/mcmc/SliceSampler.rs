#![allow(non_snake_case)]
use crate::{
    abstract_slice_sampler::{AbstractSliceSampler, Bounds},
    failure::HtsResult,
};
use rupicard_jdk::java::util::random::Random;

pub struct SliceSampler<F> {
    bounds: Bounds,
    logPDF: F,
    cache: Option<(f64, f64)>,
}

impl<F: FnMut(f64) -> HtsResult<f64>> SliceSampler<F> {
    pub fn new(logPDF: F, xMin: f64, xMax: f64, width: f64) -> HtsResult<Self> {
        Ok(Self {
            bounds: Bounds::new(xMin, xMax, width)?,
            logPDF,
            cache: None,
        })
    }

    pub fn unbounded(logPDF: F, width: f64) -> HtsResult<Self> {
        Self::new(logPDF, f64::NEG_INFINITY, f64::INFINITY, width)
    }
}

impl<F: FnMut(f64) -> HtsResult<f64>> AbstractSliceSampler for SliceSampler<F> {
    fn bounds(&self) -> Bounds {
        self.bounds
    }

    fn isGreaterThanSliceHeight(
        &mut self,
        _rng: &mut Random,
        xProposed: f64,
        xSample: f64,
        z: f64,
    ) -> HtsResult<bool> {
        if xProposed < self.bounds.xMin || self.bounds.xMax < xProposed {
            return Ok(false);
        }
        let logPDFCache = match self.cache {
            Some((x, value)) if x == xSample => value,
            _ => {
                let value = (self.logPDF)(xSample)?;
                self.cache = Some((xSample, value));
                value
            }
        };
        Ok((self.logPDF)(xProposed)? > logPDFCache - z)
    }
}

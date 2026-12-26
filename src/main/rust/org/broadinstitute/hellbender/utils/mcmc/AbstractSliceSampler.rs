//! Shared doubling and shrinkage procedure for univariate slice samplers.
#![allow(non_snake_case)]
use crate::{copy_number_argument_validation_utils::illegalArgument, failure::HtsResult};
use commons_math::distribution::sample_standard_exponential;
use rupicard_jdk::java::util::random::Random;

const MAXIMUM_NUMBER_OF_DOUBLINGS: usize = 16;
const MAXIMUM_NUMBER_OF_SLICE_SAMPLINGS: usize = 100;
const EPSILON: f64 = 1e-10;

#[derive(Clone, Copy)]
pub struct Bounds {
    pub(crate) xMin: f64,
    pub(crate) xMax: f64,
    width: f64,
}

impl Bounds {
    pub fn new(xMin: f64, xMax: f64, width: f64) -> HtsResult<Self> {
        if !(xMin < xMax) {
            return Err(illegalArgument(
                "Maximum bound must be greater than minimum bound.",
            ));
        }
        if !(width > 0.0) {
            return Err(illegalArgument("Slice-sampling width must be positive."));
        }
        Ok(Self { xMin, xMax, width })
    }

    fn interior(self, x: f64) -> f64 {
        if x.is_nan() {
            x
        } else {
            x.max(self.xMin + EPSILON).min(self.xMax - EPSILON)
        }
    }
}

/// RandomGeneratorFactory wraps one java.util.Random for the entire chain.
/// Pass its mutable borrow through each call, including shuffling.
pub trait AbstractSliceSampler {
    fn bounds(&self) -> Bounds;
    fn isGreaterThanSliceHeight(
        &mut self,
        rng: &mut Random,
        xProposed: f64,
        xSample: f64,
        z: f64,
    ) -> HtsResult<bool>;

    fn sample(&mut self, rng: &mut Random, xInitial: f64) -> HtsResult<f64> {
        let bounds = self.bounds();
        if !(bounds.xMin <= xInitial && xInitial <= bounds.xMax) {
            return Err(illegalArgument(
                "Initial point in slice sampler is not within specified range.",
            ));
        }
        let xSample = bounds.interior(xInitial);
        let z = sample_standard_exponential(|| rng.nextDouble());
        let mut xLeft = xSample - bounds.width * rng.nextDouble();
        let mut xRight = xLeft + bounds.width;
        for _ in 0..MAXIMUM_NUMBER_OF_DOUBLINGS {
            if !self.isGreaterThanSliceHeight(rng, xLeft, xSample, z)?
                && !self.isGreaterThanSliceHeight(rng, xRight, xSample, z)?
            {
                break;
            }
            // Random.nextBoolean() is the high bit of one advance of the LCG.
            if rng.nextInt() < 0 {
                xLeft -= xRight - xLeft;
            } else {
                xRight += xRight - xLeft;
            }
        }
        let mut xProposed = rng.nextDouble() * (xRight - xLeft) + xLeft;
        for _ in 0..MAXIMUM_NUMBER_OF_SLICE_SAMPLINGS {
            if self.isGreaterThanSliceHeight(rng, xProposed, xSample, z)? {
                break;
            }
            if xProposed < xSample {
                xLeft = xProposed;
            } else {
                xRight = xProposed;
            }
            xProposed = rng.nextDouble() * (xRight - xLeft) + xLeft;
        }
        Ok(bounds.interior(xProposed))
    }

    fn sampleMany(
        &mut self,
        rng: &mut Random,
        xInitial: f64,
        numSamples: i32,
    ) -> HtsResult<Vec<f64>> {
        if numSamples <= 0 {
            return Err(illegalArgument("Number of samples must be positive."));
        }
        let mut x = xInitial;
        (0..numSamples)
            .map(|_| {
                x = self.sample(rng, x)?;
                Ok(x)
            })
            .collect()
    }
}

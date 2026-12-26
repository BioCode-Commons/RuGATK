//! Ordered sample quantiles, including posterior draws for empty segments.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    decile::Decile,
    failure::{Failure, HtsResult},
};
use commons_math::inference::Percentile;

#[derive(Clone, Debug, PartialEq)]
pub struct DecileCollection {
    deciles: [f64; 9],
}

impl DecileCollection {
    pub fn new(samples: &[f64]) -> HtsResult<Self> {
        if samples.is_empty() {
            return Err(illegalArgument(
                "Cannot construct deciles for empty list of samples.",
            ));
        }
        // In an empty segment the initial draw may be finite. Its remaining
        // draws are all NaN. Percentile.setData retains these NaNs and they
        // count towards the rank, even for interpolation at integral ranks.
        let emptySegment = !samples[0].is_infinite() && samples[1..].iter().all(|x| x.is_nan());
        if !emptySegment && samples.iter().any(|x| !x.is_finite()) {
            return Err(Failure(
                69,
                "Non-finite posterior samples require the Commons Math NaN policy.".into(),
            ));
        }
        // Nine rank queries share one sorted copy. The caller's sample order
        // remains unchanged, as it does when Percentile.setData copies input.
        let mut sorted = samples.to_vec();
        if !emptySegment {
            sorted.sort_unstable_by(f64::total_cmp);
        }
        let mut deciles = [0.0; 9];
        for (i, value) in deciles.iter_mut().enumerate() {
            let percentile = Percentile::new((10 * (i + 1)) as f64).map_err(illegalArgument)?;
            *value = percentile.evaluate_sorted(&sorted);
        }
        Ok(Self { deciles })
    }

    pub fn get(&self, decile: Decile) -> f64 {
        self.deciles[decile as usize]
    }
    pub fn getAll(&self) -> &[f64; 9] {
        &self.deciles
    }
}

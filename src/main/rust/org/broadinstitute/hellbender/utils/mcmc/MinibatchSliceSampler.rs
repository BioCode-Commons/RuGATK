//! Approximate slice-height comparisons using GATK's lazy minibatch order.
#![allow(non_snake_case)]
use crate::{
    abstract_slice_sampler::{AbstractSliceSampler, Bounds},
    copy_number_argument_validation_utils::illegalArgument,
    failure::HtsResult,
};
use commons_math::distribution::student_t_cumulative_probability;
use rupicard_jdk::java::util::random::Random;

pub struct MinibatchSliceSampler<'a, Data, P, L> {
    bounds: Bounds,
    data: &'a [Data],
    logPrior: P,
    logLikelihood: L,
    minibatchSize: usize,
    approxThreshold: f64,
    priorCache: Option<(f64, f64)>,
    logLikelihoodsCache: Vec<Option<f64>>,
    prime: Option<usize>,
}

impl<'a, Data, P, L> MinibatchSliceSampler<'a, Data, P, L>
where
    P: Fn(f64) -> f64,
    L: Fn(&Data, f64) -> HtsResult<f64>,
{
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        data: &'a [Data],
        logPrior: P,
        logLikelihood: L,
        xMin: f64,
        xMax: f64,
        width: f64,
        minibatchSize: i32,
        approxThreshold: f64,
    ) -> HtsResult<Self> {
        let bounds = Bounds::new(xMin, xMax, width)?;
        if minibatchSize <= 1 {
            return Err(illegalArgument("Minibatch size must be greater than 1."));
        }
        if !(approxThreshold >= 0.0) {
            return Err(illegalArgument(
                "Minibatch approximation threshold must be non-negative.",
            ));
        }
        let minibatchSize = minibatchSize as usize;
        let prime = (data.len() / minibatchSize > 1).then(|| nextPrime(data.len()));
        Ok(Self {
            bounds,
            data,
            logPrior,
            logLikelihood,
            minibatchSize,
            approxThreshold,
            priorCache: None,
            logLikelihoodsCache: vec![None; data.len()],
            prime,
        })
    }

    pub fn unbounded(
        data: &'a [Data],
        logPrior: P,
        logLikelihood: L,
        width: f64,
        minibatchSize: i32,
        approxThreshold: f64,
    ) -> HtsResult<Self> {
        Self::new(
            data,
            logPrior,
            logLikelihood,
            f64::NEG_INFINITY,
            f64::INFINITY,
            width,
            minibatchSize,
            approxThreshold,
        )
    }
}

impl<Data, P, L> AbstractSliceSampler for MinibatchSliceSampler<'_, Data, P, L>
where
    P: Fn(f64) -> f64,
    L: Fn(&Data, f64) -> HtsResult<f64>,
{
    fn bounds(&self) -> Bounds {
        self.bounds
    }

    fn isGreaterThanSliceHeight(
        &mut self,
        rng: &mut Random,
        xProposed: f64,
        xSample: f64,
        z: f64,
    ) -> HtsResult<bool> {
        if xProposed < self.bounds.xMin || self.bounds.xMax < xProposed {
            return Ok(false);
        }
        let logPriorCache = match self.priorCache {
            Some((x, value)) if x == xSample => value,
            _ => {
                let value = (self.logPrior)(xSample);
                self.priorCache = Some((xSample, value));
                self.logLikelihoodsCache.fill(None);
                value
            }
        };
        let n = self.data.len();
        if n == 0 {
            return Ok((self.logPrior)(xProposed) > logPriorCache - z);
        }
        let mu0 = (logPriorCache - (self.logPrior)(xProposed) - z) / n as f64;
        // Deliberate floor division, leaving a partial tail unseen for n > batch.
        let batches = (n / self.minibatchSize).max(1);
        let mut iter = match self.prime {
            Some(p) => Some(lazyShuffleIterator(rng, n, p)?),
            None => None,
        };
        let mut seen = 0;
        let (mut mean, mut squaredMean) = (0.0, 0.0);
        for _ in 0..batches {
            let end = n.min(seen + self.minibatchSize);
            let (mut sum, mut squaredSum) = (0.0, 0.0);
            for row in seen..end {
                let i = iter
                    .as_mut()
                    .map_or(row, |indices| indices.next().expect("bounded batch"));
                let item = &self.data[i];
                let cached = match self.logLikelihoodsCache[i] {
                    Some(y) => y,
                    None => {
                        let y = (self.logLikelihood)(item, xSample)?;
                        self.logLikelihoodsCache[i] = Some(y);
                        y
                    }
                };
                let difference = (self.logLikelihood)(item, xProposed)? - cached;
                sum += difference;
                squaredSum += difference * difference;
            }
            mean = (seen as f64 * mean + sum) / end as f64;
            squaredMean = (seen as f64 * squaredMean + squaredSum) / end as f64;
            seen = end;
            if batches == 1 {
                break;
            }
            let s = (1.0 - seen as f64 / n as f64).sqrt()
                * ((squaredMean - mean * mean) / (seen - 1) as f64).sqrt();
            let delta = 1.0
                - student_t_cumulative_probability(((mean - mu0) / s).abs(), (seen - 1) as i32)
                    .map_err(illegalArgument)?;
            if delta < self.approxThreshold {
                break;
            }
        }
        Ok(mean > mu0)
    }
}

// Primes.nextPrime on the positive, signed 32-bit list-size domain.
fn nextPrime(n: usize) -> usize {
    if n <= 2 {
        return 2;
    }
    let mut candidate = n | 1;
    loop {
        let mut d = 3;
        while d <= candidate / d && candidate % d != 0 {
            d += 2;
        }
        if d > candidate / d {
            return candidate;
        }
        candidate += 2;
    }
}

fn lazyShuffleIterator(
    rng: &mut Random,
    n: usize,
    prime: usize,
) -> HtsResult<impl Iterator<Item = usize>> {
    let bound = i32::try_from(n).map_err(illegalArgument)?;
    let increment = rng
        .nextIntBounded(bound)
        .map_err(|_| illegalArgument("bound must be positive"))? as usize
        + 1;
    let mut index = increment;
    Ok((0..n).map(move |_| loop {
        index = (index + increment) % prime;
        if index < n {
            return index;
        }
    }))
}

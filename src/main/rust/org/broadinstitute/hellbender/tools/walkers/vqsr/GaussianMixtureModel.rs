//! Variational Bayes Gaussian mixtures for VariantRecalibrator.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    multivariate_gaussian::MultivariateGaussian,
    queryname_sam::exception,
    variant_datum::VariantDatum,
    variant_recalibrator_argument_collection::VariantRecalibratorArgumentCollection as Settings,
    variant_recalibrator_engine::{ln, log10, pow10},
};
use rupicard_jdk::java::{lang::math, util::random::Random};

pub(crate) struct GaussianMixtureModel {
    pub gaussians: Vec<MultivariateGaussian>,
    probabilities: Vec<f64>,
}

// DoubleStream.sum uses compensated summation. MathUtils.sum(double[])
// in normalizeLog10DeleteMePlease instead uses plain ordered additions.
fn streamSum(values: impl Iterator<Item = f64>) -> f64 {
    let (mut sum, mut compensation, mut simple) = (0., 0., 0.);
    for v in values {
        let tmp = v - compensation;
        let next = sum + tmp;
        compensation = (next - sum) - tmp;
        sum = next;
        simple += v;
    }
    let corrected = sum - compensation;
    if corrected.is_nan() && simple.is_infinite() {
        simple
    } else {
        corrected
    }
}

fn normalizeLog10DeleteMePlease(values: &mut [f64], takeLog10OfOutput: bool) {
    let mut max = values[0];
    for &x in &values[1..] {
        if x > max {
            max = x
        }
    }
    let mut sum = 0.;
    for v in &mut *values {
        let weight = pow10(*v - max);
        sum += weight;
        if !takeLog10OfOutput {
            *v = weight
        }
    }
    if takeLog10OfOutput {
        let norm = log10(sum);
        for v in values {
            *v = *v - max - norm
        }
    } else {
        for v in values {
            *v /= sum
        }
    }
}

// The GATK 4.7 array overload adds 1 *after* summing all other terms.
// The two-element and legacy overloads differ when there are three modes.
fn nanTolerantLog10SumLog10(values: &[f64]) -> HtsResult<f64> {
    if values.len() == 1 {
        return Ok(values[0]);
    }
    let mut first = 0;
    for (i, &v) in values.iter().enumerate() {
        if v.is_nan() {
            return Ok(f64::NAN);
        }
        if v > values[first] {
            first = i
        }
    }
    let max = values[first];
    if max == f64::NEG_INFINITY {
        return Ok(max);
    }
    let mut sum = 0.;
    for (i, &v) in values.iter().enumerate() {
        if i != first {
            sum += pow10(v - max)
        }
    }
    let sum = 1. + sum;
    if !sum.is_finite() {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            "log10p values must be non-infinite and non-NAN",
        ));
    }
    Ok(max + log10(sum))
}

impl GaussianMixtureModel {
    pub fn new(k: usize, nrows: usize, ncols: usize) -> Self {
        Self {
            gaussians: (0..k)
                .map(|_| MultivariateGaussian::new(nrows, ncols))
                .collect(),
            probabilities: vec![0.; k],
        }
    }
    pub fn initializeRandomModel(
        &mut self,
        data: &[VariantDatum],
        rows: &[usize],
        cfg: &Settings,
        rng: &mut Random,
    ) -> HtsResult<()> {
        for g in &mut self.gaussians {
            g.initializeRandomMu(rng)
        }
        self.initializeMeansUsingKMeans(data, rows, cfg.NUM_KMEANS_ITERATIONS, rng)?;
        let p = 1. / self.gaussians.len() as f64;
        for g in &mut self.gaussians {
            g.pMixtureLog10 = log10(p);
            g.sumProb = p;
            g.initializeRandomSigma(rng);
            g.hyperParameter_a = cfg.PRIOR_COUNTS;
            g.hyperParameter_b = cfg.SHRINKAGE;
            g.hyperParameter_lambda = cfg.DIRICHLET_PARAMETER;
        }
        Ok(())
    }
    fn initializeMeansUsingKMeans(
        &mut self,
        data: &[VariantDatum],
        rows: &[usize],
        iterations: i32,
        rng: &mut Random,
    ) -> HtsResult<()> {
        let mut assignment = vec![0; rows.len()];
        let mut counts = vec![0usize; self.gaussians.len()];
        for _ in 0..iterations {
            for (a, &i) in assignment.iter_mut().zip(rows) {
                let mut min = f64::MAX;
                for (k, g) in self.gaussians.iter().enumerate() {
                    let dist = g.calculateDistanceFromMeanSquared(&data[i]);
                    if dist < min {
                        min = dist;
                        *a = k
                    }
                }
                if min == f64::MAX {
                    return Err(exception(
                        "java.lang.NullPointerException",
                        "No finite Gaussian assignment",
                    ));
                }
            }
            counts.fill(0);
            for g in &mut self.gaussians {
                g.mu.fill(0.)
            }
            for (&a, &i) in assignment.iter().zip(rows) {
                self.gaussians[a].incrementMu(&data[i], 1.);
                counts[a] += 1;
            }
            for (g, &n) in self.gaussians.iter_mut().zip(&counts) {
                if n > 0 {
                    g.divideEqualsMu(n as f64)
                } else {
                    g.initializeRandomMu(rng)
                }
            }
        }
        Ok(())
    }
    pub fn normalizePMixtureLog10(&mut self) -> f64 {
        let logSum = log10(streamSum(self.gaussians.iter().map(|g| g.sumProb)));
        for (g, v) in self.gaussians.iter().zip(&mut self.probabilities) {
            *v = log10(g.sumProb) - logSum;
        }
        normalizeLog10DeleteMePlease(&mut self.probabilities, true);
        let mut diff = 0.;
        for (g, &v) in self.gaussians.iter_mut().zip(&self.probabilities) {
            diff += (v - g.pMixtureLog10).abs();
            g.pMixtureLog10 = v;
        }
        diff
    }
    pub fn expectationStep(&mut self, data: &[VariantDatum], rows: &[usize]) -> HtsResult<()> {
        let sum = streamSum(self.gaussians.iter().map(|g| g.hyperParameter_lambda));
        for g in &mut self.gaussians {
            g.precomputeDenominatorForVariationalBayes(sum)?;
        }
        for &i in rows {
            for (g, v) in self.gaussians.iter().zip(&mut self.probabilities) {
                *v = g.evaluateDatumLog10(&data[i]);
            }
            normalizeLog10DeleteMePlease(&mut self.probabilities, false);
            for (g, &v) in self.gaussians.iter_mut().zip(&self.probabilities) {
                g.pVarInGaussian.push(v);
            }
        }
        Ok(())
    }
    pub fn maximizationStep(&mut self, data: &[VariantDatum], rows: &[usize], cfg: &Settings) {
        for g in &mut self.gaussians {
            g.maximizeGaussian(data, rows, cfg)
        }
    }
    pub fn evaluateFinalModelParameters(&mut self, data: &[VariantDatum], rows: &[usize]) {
        for g in &mut self.gaussians {
            g.evaluateFinalModelParameters(data, rows)
        }
        self.normalizePMixtureLog10();
    }
    fn logLikelihood(&mut self, d: &VariantDatum) -> HtsResult<f64> {
        for (g, v) in self.gaussians.iter().zip(&mut self.probabilities) {
            *v = g.pMixtureLog10 + g.evaluateDatumLog10(d);
        }
        nanTolerantLog10SumLog10(&self.probabilities)
    }
    pub fn evaluateDatum(&mut self, d: &mut VariantDatum, rng: &mut Random) -> HtsResult<f64> {
        if !d.isNull.contains(&true) {
            return self.logLikelihood(d);
        }
        self.evaluateDatumMarginalized(d, rng)
    }
    fn evaluateDatumMarginalized(
        &mut self,
        d: &mut VariantDatum,
        rng: &mut Random,
    ) -> HtsResult<f64> {
        let mut sum = 0.;
        let mut count = 0;
        // Each missing dimension retains the final random draw when
        // marginalizing the next one, as it does in the Java datum.
        for i in 0..d.isNull.len() {
            if d.isNull[i] {
                for _ in 0..20 {
                    d.annotations[i] = rng.nextGaussian();
                    sum += pow10(self.logLikelihood(d)?);
                    count += 1;
                }
            }
        }
        Ok(log10(sum / count as f64))
    }
    pub fn evaluateDatumInOneDimension(&mut self, d: &VariantDatum, i: usize) -> HtsResult<f64> {
        for (g, v) in self.gaussians.iter().zip(&mut self.probabilities) {
            *v = g.pMixtureLog10;
            if *v != f64::NEG_INFINITY {
                // As in MathUtils.normalDistributionLog10, use the diagonal
                // entry itself as sd, retaining the original scale.
                let sd = g.sigma[i][i];
                let delta = d.annotations[i] - g.mu[i];
                if sd.is_nan() || sd < 0. {
                    return Err(exception(
                        "java.lang.IllegalArgumentException",
                        "sd: Standard deviation of normal must be > 0",
                    ));
                }
                if !sd.is_finite() || !d.annotations[i].is_finite() || !g.mu[i].is_finite() {
                    return Err(exception("java.lang.IllegalArgumentException","mean, sd, or, x : Normal parameters must be well formatted (non-INF, non-NAN)"));
                }
                let a = -log10(sd * math::sqrt(std::f64::consts::TAU));
                let b = -((delta * delta) / (2. * (sd * sd))) / ln(10.);
                *v += a + b;
            }
        }
        nanTolerantLog10SumLog10(&self.probabilities)
    }
}

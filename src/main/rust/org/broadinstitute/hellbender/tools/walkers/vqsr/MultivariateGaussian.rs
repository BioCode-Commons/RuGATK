//! Full covariance Gaussian used by the VQSR variational Bayes engine.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    variant_datum::VariantDatum,
    variant_recalibrator_argument_collection::VariantRecalibratorArgumentCollection as Settings,
    variant_recalibrator_engine::{ln, log10},
    variant_walker::native::user,
};
use commons_math::{linear::JamaMatrix as Matrix, special::digamma};
use rupicard_jdk::java::util::random::Random;

pub(crate) struct MultivariateGaussian {
    pub pMixtureLog10: f64,
    pub sumProb: f64,
    pub mu: Vec<f64>,
    pub sigma: Matrix,
    pub hyperParameter_a: f64,
    pub hyperParameter_b: f64,
    pub hyperParameter_lambda: f64,
    cachedDenomLog10: f64,
    cachedSigmaInverse: Matrix,
    pub pVarInGaussian: Vec<f64>,
}

impl MultivariateGaussian {
    pub fn new(numVariants: usize, numAnnotations: usize) -> Self {
        Self {
            pMixtureLog10: 0.,
            sumProb: 0.,
            mu: vec![0.; numAnnotations],
            sigma: Matrix::new(numAnnotations),
            hyperParameter_a: 0.,
            hyperParameter_b: 0.,
            hyperParameter_lambda: 0.,
            cachedDenomLog10: 0.,
            cachedSigmaInverse: Matrix::new(0),
            pVarInGaussian: Vec::with_capacity(numVariants),
        }
    }

    pub fn initializeRandomMu(&mut self, random: &mut Random) {
        for x in &mut self.mu {
            *x = -4.0 + 8.0 * random.nextDouble();
        }
    }

    pub fn initializeRandomSigma(&mut self, random: &mut Random) {
        for i in 0..self.mu.len() {
            for j in i..self.mu.len() {
                let value = 0.55 + 1.25 * random.nextDouble();
                // nextBoolean() and the high bit of nextInt() consume one LCG step.
                self.sigma[j][i] = if random.nextInt() < 0 { -value } else { value };
            }
        }
        self.sigma = self.sigma.timesTranspose();
    }

    pub fn calculateDistanceFromMeanSquared(&self, d: &VariantDatum) -> f64 {
        self.mu.iter().zip(&d.annotations).fold(0., |sum, (a, b)| {
            let x = b - a;
            sum + x * x
        })
    }
    pub fn incrementMu(&mut self, d: &VariantDatum, prob: f64) {
        for (x, y) in self.mu.iter_mut().zip(&d.annotations) {
            *x += prob * y
        }
    }
    pub fn divideEqualsMu(&mut self, n: f64) {
        for x in &mut self.mu {
            *x /= n;
        }
    }

    fn precomputeInverse(&mut self) -> HtsResult<f64> {
        let lu = self.sigma.lu();
        self.cachedSigmaInverse=lu.inverse().ok_or_else(||user("Error during clustering. Most likely there are too few variants used during Gaussian mixture modeling. Please consider raising the number of variants used to train the negative model (via --percentBadVariants 0.05, for example) or lowering the maximum number of Gaussians to use in the model (via --maxGaussians 4, for example)."))?;
        Ok(lu.det())
    }
    pub fn precomputeDenominatorForEvaluation(&mut self) -> HtsResult<bool> {
        if self.pMixtureLog10 == f64::NEG_INFINITY {
            return Ok(true);
        }
        let det = self.precomputeInverse()?;
        use crate::math_utils_native::reciprocalEstimate;
        use rupicard_jdk::java::lang::math::pow_negative_halves_with_reciprocal as pow;
        self.cachedDenomLog10 = log10(pow(
            std::f64::consts::TAU,
            self.mu.len(),
            reciprocalEstimate,
        )) + log10(pow(det, 1, reciprocalEstimate));
        Ok(!self.cachedDenomLog10.is_nan() && det >= 1e-200)
    }
    pub fn precomputeDenominatorForVariationalBayes(
        &mut self,
        sumHyperParameterLambda: f64,
    ) -> HtsResult<()> {
        let det = self.precomputeInverse()?;
        self.cachedSigmaInverse.timesEquals(self.hyperParameter_a);
        let n = self.mu.len();
        let mut sum = 0.;
        for j in 1..=n {
            sum += digamma((self.hyperParameter_a + 1.0 - j as f64) / 2.0);
        }
        sum -= ln(det);
        sum += ln(2.) * n as f64;
        let lambda = 0.5 * sum;
        let pi = digamma(self.hyperParameter_lambda) - digamma(sumHyperParameterLambda);
        let beta = -(n as f64) / (2.0 * self.hyperParameter_b);
        self.cachedDenomLog10 = (pi / ln(10.)) + (lambda / ln(10.)) + (beta / ln(10.));
        Ok(())
    }
    pub fn evaluateDatumLog10(&self, d: &VariantDatum) -> f64 {
        if self.pMixtureLog10 == f64::NEG_INFINITY {
            return f64::NEG_INFINITY;
        }
        let mut sum = 0.;
        for i in 0..self.mu.len() {
            let mut product = 0.;
            for j in 0..self.mu.len() {
                product += (d.annotations[j] - self.mu[j]) * self.cachedSigmaInverse[j][i];
            }
            sum += product * (d.annotations[i] - self.mu[i]);
        }
        (-0.5 * sum) / ln(10.) + self.cachedDenomLog10
    }
    /// Both parameter updates use the same sequence of weighted additions.
    /// The diagonal adjustment is added once per datum, even for zero weight.
    fn accumulate(&mut self, data: &[VariantDatum], rows: &[usize], initial: f64) {
        self.sumProb = initial;
        self.mu.fill(0.);
        self.sigma.fill(0.);
        for (k, &i) in rows.iter().enumerate() {
            let prob = self.pVarInGaussian[k];
            self.sumProb += prob;
            self.incrementMu(&data[i], prob);
        }
        self.divideEqualsMu(self.sumProb);
        for (&prob, &row) in self.pVarInGaussian.iter().zip(rows) {
            let v = &data[row].annotations;
            for i in 0..v.len() {
                let a = prob * (v[i] - self.mu[i]);
                for j in 0..v.len() {
                    let reg = if i == j { 1e-6 } else { 0. };
                    self.sigma[i][j] += a * (v[j] - self.mu[j]) + reg;
                }
            }
        }
        self.pVarInGaussian.clear();
    }
    pub fn maximizeGaussian(&mut self, data: &[VariantDatum], rows: &[usize], cfg: &Settings) {
        self.accumulate(data, rows, 1e-10);
        let shrinkage = cfg.SHRINKAGE;
        let factor = (shrinkage * self.sumProb) / (shrinkage + self.sumProb);
        // Empirical mu is zero. Empirical covariance is inverse(200 I).
        for i in 0..self.mu.len() {
            let delta = factor * (self.mu[i] - 0.);
            for j in 0..self.mu.len() {
                self.sigma[i][j] += if i == j { 1. / 200. } else { 0. };
                self.sigma[i][j] += delta * (self.mu[j] - 0.);
            }
        }
        for x in &mut self.mu {
            *x = (self.sumProb * *x + shrinkage * 0.) / (self.sumProb + shrinkage)
        }
        self.hyperParameter_a = self.sumProb + cfg.PRIOR_COUNTS;
        self.hyperParameter_b = self.sumProb + shrinkage;
        self.hyperParameter_lambda = self.sumProb + cfg.DIRICHLET_PARAMETER;
    }
    pub fn evaluateFinalModelParameters(&mut self, data: &[VariantDatum], rows: &[usize]) {
        self.accumulate(data, rows, 0.);
        self.sigma.timesEquals(1. / self.sumProb);
    }
}

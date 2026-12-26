//! Broad beta-binomial clusters and their Dirichlet prior correction.
#![allow(non_snake_case)]
use crate::{
    allele_fraction_cluster::{responsibility, AlleleFractionCluster},
    annotation_utils_native::formatTwoDecimals as fmt,
    beta_binomial_distribution_native::{BetaBinomialDistribution, Observation},
    beta_distribution_shape::BetaDistributionShape as Shape,
    failure::HtsResult,
    somatic_datum::Datum,
    somatic_likelihoods_engine::logDirichletNormalization,
};
use commons_math::special::digamma;
use rupicard_jdk::java::lang::math::max_f64;
const RATE: f64 = 0.01;
const NUM_EPOCHS: usize = 10;
pub struct BetaBinomialCluster {
    betaDistributionShape: Shape,
}

pub(crate) fn logLikelihood(shape: &Shape, totalCount: i32, altCount: i32) -> HtsResult<f64> {
    let model = BetaBinomialDistribution::new(shape.getAlpha(), shape.getBeta())?;
    Ok(model.logProbability(&Observation::new(totalCount, altCount)?))
}

pub(crate) fn correctedLogLikelihood(datum: &Datum, shape: &Shape) -> f64 {
    let alt = datum.getAltCount();
    let reference = datum.getTotalCount().wrapping_sub(alt);
    datum.getTumorLogOdds() + logOddsCorrection(&Shape::FLAT_BETA, shape, alt, reference)
}

fn logOddsCorrection(original: &Shape, new: &Shape, altCount: i32, refCount: i32) -> f64 {
    let alt = f64::from(altCount);
    let reference = f64::from(refCount);
    let g = |a, b| logDirichletNormalization(&[a, b]);
    g(new.getAlpha(), new.getBeta())
        - g(new.getAlpha() + alt, new.getBeta() + reference)
        - g(original.getAlpha(), original.getBeta())
        + g(original.getAlpha() + alt, original.getBeta() + reference)
}

impl BetaBinomialCluster {
    pub fn new(betaDistributionShape: Shape) -> Self {
        Self {
            betaDistributionShape,
        }
    }
}
impl AlleleFractionCluster for BetaBinomialCluster {
    fn correctedLogLikelihood(&self, datum: &Datum) -> f64 {
        correctedLogLikelihood(datum, &self.betaDistributionShape)
    }
    fn logLikelihood(&self, totalCount: i32, altCount: i32) -> HtsResult<f64> {
        logLikelihood(&self.betaDistributionShape, totalCount, altCount)
    }
    fn learn(&mut self, data: &[Datum], responsibilities: &[f64]) -> HtsResult<()> {
        let mut alpha = self.betaDistributionShape.getAlpha();
        let mut beta = self.betaDistributionShape.getBeta();
        for _ in 0..NUM_EPOCHS {
            for (n, d) in data.iter().enumerate() {
                let alt = d.getAltCount();
                let reference = d.getTotalCount().wrapping_sub(alt);
                let totalGrad = digamma(f64::from(d.getTotalCount()) + alpha + beta);
                let shapeGrad = digamma(alpha + beta);
                let alphaGradient =
                    digamma(alpha + f64::from(alt)) - totalGrad - digamma(alpha) + shapeGrad;
                let betaGradient =
                    digamma(beta + f64::from(reference)) - totalGrad - digamma(beta) + shapeGrad;
                let r = responsibility(responsibilities, n)?;
                alpha = max_f64(alpha + RATE * alphaGradient * r, 1.);
                beta = max_f64(beta + RATE * betaGradient * r, 0.5);
            }
        }
        self.betaDistributionShape = Shape::new(alpha, beta)?;
        Ok(())
    }
    fn toString(&self) -> String {
        format!(
            "alpha = {}, beta = {}",
            fmt(self.betaDistributionShape.getAlpha()),
            fmt(self.betaDistributionShape.getBeta())
        )
    }
}

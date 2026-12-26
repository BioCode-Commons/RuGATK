//! Discrete allele-fraction clusters, with the original fuzzy-binomial shape.
#![allow(non_snake_case)]
use crate::{
    allele_fraction_cluster::{responsibility, AlleleFractionCluster},
    annotation_utils_native::formatThreeDecimals,
    beta_binomial_cluster,
    beta_distribution_shape::BetaDistributionShape as Shape,
    failure::HtsResult,
    somatic_datum::Datum,
};
use rupicard_jdk::java::lang::math::min_f64;
const STD_DEV_OVER_MEAN: f64 = 0.01;
pub struct BinomialCluster {
    betaDistributionShape: Shape,
}
fn getFuzzyBinomial(unboundedMean: f64) -> HtsResult<Shape> {
    let mean = min_f64(unboundedMean, 1. - STD_DEV_OVER_MEAN);
    let alphaPlusBeta = (1. - mean) / (mean * (STD_DEV_OVER_MEAN * STD_DEV_OVER_MEAN)) - 1.;
    let alpha = mean * alphaPlusBeta;
    Shape::new(alpha, alphaPlusBeta - alpha)
}
impl BinomialCluster {
    pub fn new(mean: f64) -> HtsResult<Self> {
        Ok(Self {
            betaDistributionShape: getFuzzyBinomial(mean)?,
        })
    }
}
impl AlleleFractionCluster for BinomialCluster {
    fn correctedLogLikelihood(&self, d: &Datum) -> f64 {
        beta_binomial_cluster::correctedLogLikelihood(d, &self.betaDistributionShape)
    }
    fn logLikelihood(&self, totalCount: i32, altCount: i32) -> HtsResult<f64> {
        beta_binomial_cluster::logLikelihood(&self.betaDistributionShape, totalCount, altCount)
    }
    fn learn(&mut self, data: &[Datum], responsibilities: &[f64]) -> HtsResult<()> {
        if data.len() > responsibilities.len() {
            responsibility(responsibilities, responsibilities.len())?;
        }
        // Two sequential JDK double reductions with the same encounter order.
        let weighted = |count: fn(&Datum) -> i32| {
            crate::somatic_clustering_model::streamSum(
                data.iter()
                    .zip(responsibilities)
                    .map(|(d, &r)| f64::from(count(d)) * r),
            ) + 0.0001
        };
        let alt = weighted(Datum::getAltCount);
        let total = weighted(Datum::getTotalCount);
        self.betaDistributionShape = getFuzzyBinomial(alt / total)?;
        Ok(())
    }
    fn toString(&self) -> String {
        let a = self.betaDistributionShape.getAlpha();
        let b = self.betaDistributionShape.getBeta();
        format!("mean = {}", formatThreeDecimals(a / (a + b)))
    }
}

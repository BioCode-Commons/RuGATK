//! Threshold selection over ordered Mutect2 allele probabilities.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{failure::HtsResult, queryname_sam::exception};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strategy {
    CONSTANT,
    FALSE_DISCOVERY_RATE,
    OPTIMAL_F_SCORE,
}

pub struct ThresholdCalculator {
    strategy: Option<Strategy>,
    maxFalseDiscoveryRate: f64,
    fScoreBeta: f64,
    threshold: f64,
    errorProbabilities: Vec<f64>,
}
fn sorted(posteriors: &mut [f64]) {
    // Double.compare puts NaN last, retaining equal-key input order.
    posteriors.sort_by(|a, b| match (a.is_nan(), b.is_nan()) {
        (false, false) => a.total_cmp(b),
        (x, y) => x.cmp(&y),
    });
}
fn expectedTruePositives(posteriors: &[f64]) -> f64 {
    // JDK sequential DoubleStream.sum including the infinite-sum fallback.
    let (mut sum, mut compensation, mut simple) = (0., 0., 0.);
    for &p in posteriors {
        let value = 1. - p;
        let tmp = value - compensation;
        let next = sum + tmp;
        compensation = (next - sum) - tmp;
        sum = next;
        simple += value;
    }
    let corrected = sum - compensation;
    if corrected.is_nan() && simple.is_infinite() {
        simple
    } else {
        corrected
    }
}
impl ThresholdCalculator {
    pub fn new(
        strategy: Strategy,
        initialThreshold: f64,
        maxFalseDiscoveryRate: f64,
        fScoreBeta: f64,
    ) -> Self {
        Self::newNullable(Some(strategy), initialThreshold, maxFalseDiscoveryRate, fScoreBeta)
    }
    /// Barclay permits an explicitly cleared enum. Preserve the original
    /// failure when relearning first dereferences it, after model updates.
    pub fn newNullable(
        strategy: Option<Strategy>, initialThreshold: f64,
        maxFalseDiscoveryRate: f64, fScoreBeta: f64,
    ) -> Self {
        Self {
            strategy,
            threshold: initialThreshold,
            maxFalseDiscoveryRate,
            fScoreBeta,
            errorProbabilities: Vec::new(),
        }
    }
    pub fn addCombinedErrorProbabilites(&mut self, probs: &[f64]) {
        self.errorProbabilities.extend_from_slice(probs)
    }
    pub fn clear(&mut self) {
        self.errorProbabilities.clear()
    }
    pub fn getThreshold(&self) -> f64 {
        self.threshold
    }
    pub fn relearnThresholdAndClearAcumulatedProbabilities(&mut self) -> HtsResult<()> {
        match self.strategy.ok_or_else(|| exception(
            "java.lang.NullPointerException",
            "Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.mutect.filtering.ThresholdCalculator$Strategy.ordinal()\" because \"this.strategy\" is null",
        ))? {
            Strategy::CONSTANT => {}
            Strategy::FALSE_DISCOVERY_RATE => {
                self.threshold = Self::calculateThresholdBasedOnFalseDiscoveryRate(
                    &mut self.errorProbabilities,
                    self.maxFalseDiscoveryRate,
                )?
            }
            Strategy::OPTIMAL_F_SCORE => {
                self.threshold = Self::calculateThresholdBasedOnOptimalFScore(
                    &mut self.errorProbabilities,
                    self.fScoreBeta,
                )?
            }
        }
        self.clear();
        Ok(())
    }
    pub fn calculateThresholdBasedOnOptimalFScore(
        posteriors: &mut [f64],
        beta: f64,
    ) -> HtsResult<f64> {
        if !(beta >= 0.) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "requested F-score beta must be non-negative",
            ));
        }
        sorted(posteriors);
        let mut falseNegatives = expectedTruePositives(posteriors);
        let (mut truePositives, mut falsePositives) = (0., 0.);
        let (mut optimalIndexInclusive, mut optimalFScore) = (None, 0.);
        let betaSquared = beta * beta;
        for (n, &p) in posteriors.iter().enumerate() {
            truePositives += 1. - p;
            falsePositives += p;
            falseNegatives -= 1. - p;
            let scaled = (1. + betaSquared) * truePositives;
            let score = scaled / (scaled + betaSquared * falseNegatives + falsePositives);
            if score >= optimalFScore {
                optimalIndexInclusive = Some(n);
                optimalFScore = score
            }
        }
        Ok(match optimalIndexInclusive {
            None => 0.,
            Some(i) if i + 1 == posteriors.len() => 1.,
            Some(i) => posteriors[i],
        })
    }
    pub fn calculateThresholdBasedOnFalseDiscoveryRate(
        posteriors: &mut [f64],
        requestedFPR: f64,
    ) -> HtsResult<f64> {
        if !(requestedFPR >= 0.) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "requested FPR must be non-negative",
            ));
        }
        sorted(posteriors);
        let mut cumulativeExpectedFPs = 0.;
        for (i, &p) in posteriors.iter().enumerate() {
            if (cumulativeExpectedFPs + p) / (i + 1) as f64 > requestedFPR {
                return Ok(if i > 0 { posteriors[i - 1] } else { 0. });
            }
            cumulativeExpectedFPs += p;
        }
        Ok(1.)
    }
}

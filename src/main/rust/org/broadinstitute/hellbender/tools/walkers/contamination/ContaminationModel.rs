//! ContaminationModel.java. Fit sample MAFs and contamination jointly,
//! then estimate contamination and its standard error from homozygous loci.
#![allow(non_snake_case)]
use crate::{
    contamination_segmenter_native::{findSegments, Segment},
    copy_ratio_segment::doubleStreamSum,
    failure::HtsResult,
    kernel_segmenter::double_cmp,
    math_utils::binarySearchFindZero,
    pileup_summary_native::PileupSummary,
    queryname_sam::exception,
};
use commons_math::{
    distribution::BinomialDistribution,
    inference::Percentile,
    optim::{maximize, BrentError, UnivariatePointValuePair},
};
use rupicard_jdk::java::lang::math::{max_f64, min_f64, round_f64, sqrt};
use std::collections::HashSet;

pub(crate) struct ContaminationModel<'a> {
    contamination: f64,
    errorRate: f64,
    minorAlleleFractions: Vec<f64>,
    segments: Vec<Segment<'a>>,
}

fn optimize(
    objective: impl FnMut(f64) -> HtsResult<f64>, min: f64, guess: f64, tolerance: f64, limit: usize,
) -> HtsResult<UnivariatePointValuePair> {
    maximize(objective, min, 0.5, guess, tolerance, tolerance, limit).map_err(|error| match error {
        BrentError::Objective(failure) => failure,
        BrentError::TooManyEvaluations => exception(
            "org.apache.commons.math3.exception.TooManyEvaluationsException",
            format!("illegal state: maximal count ({limit}) exceeded: evaluations"),
        ),
        _ => unreachable!("fixed valid Brent parameters"),
    })
}

fn calculateErrorRate(sites: &[PileupSummary]) -> f64 {
    // The upstream mapToInt().sum() wraps before widening to long.
    let total = sites.iter().fold(0_i32, |n, s| n.wrapping_add(s.getTotalCount()));
    let other = sites.iter().fold(0_i32, |n, s| n.wrapping_add(s.otherAltsCount));
    1.5 * (f64::from(other) / f64::from(total))
}

fn genotypeLikelihoods(site: &PileupSummary, c: f64, errorRate: f64, maf: f64) -> HtsResult<[f64; 4]> {
    let f = site.alleleFrequency;
    let k = site.altCount;
    let n = k.wrapping_add(site.refCount);
    let mut values = [(1. - f) * (1. - f), f * (1. - f), f * (1. - f), f * f];
    for (value, af) in values.iter_mut().zip([errorRate / 3., maf, 1. - maf, 1. - errorRate]) {
        let p = (1. - c) * af + c * f;
        let binomial = BinomialDistribution::new(n, p).map_err(|_| {
            if n < 0 {
                exception("org.apache.commons.math3.exception.NotPositiveException",
                    format!("number of trials ({n})"))
            } else {
                exception("org.apache.commons.math3.exception.OutOfRangeException",
                    format!("{p} out of [0, 1] range"))
            }
        })?;
        *value *= binomial.probability_35(k);
    }
    Ok(values)
}

#[cfg(not(target_arch = "x86_64"))]
fn segmentLogLikelihood(_: &[&PileupSummary], _: f64, _: f64, _: f64) -> HtsResult<f64> {
    Err(crate::failure::Failure(69,
        "The pinned HotSpot Math.log reciprocal estimate requires x86_64".into()))
}

#[cfg(target_arch = "x86_64")]
fn segmentLogLikelihood(
    segment: &[&PileupSummary], contamination: f64, errorRate: f64, maf: f64,
) -> HtsResult<f64> {
    let mut failure = None;
    let logs = segment.iter().map_while(|site| {
        match genotypeLikelihoods(site, contamination, errorRate, maf) {
            Ok(values) => {
                let sum = values.into_iter().fold(0., |s, x| s + x);
                Some(rupicard_jdk::java::lang::math::log_with_reciprocal(
                    sum, crate::math_utils_native::reciprocalEstimate,
                ))
            }
            Err(error) => {
                failure = Some(error);
                None
            }
        }
    });
    let total = doubleStreamSum(logs);
    failure.map_or(Ok(total), Err)
}

fn getNonLOHSegments(segments: &[Segment<'_>], mafs: &[f64]) -> Vec<usize> {
    let n: usize = segments.iter().map(Vec::len).sum();
    let mut minMaf = 0.4;
    while minMaf > 0. {
        let indexes: Vec<_> = (0..mafs.len()).filter(|&i| mafs[i] > minMaf).collect();
        let used: usize = indexes.iter().map(|&i| segments[i].len()).sum();
        if used as f64 / n as f64 > 0.25 {
            return indexes;
        }
        minMaf -= 0.04;
    }
    (0..segments.len()).collect()
}

fn calculateContamination(errorRate: f64, segments: &[Segment<'_>], mafs: &[f64]) -> HtsResult<f64> {
    let indexes = getNonLOHSegments(segments, mafs);
    let modelLogLikelihood = |c| {
        // IndexRange.sum adds segment totals in order, without compensation.
        let mut result = 0.;
        for &i in &indexes {
            result += segmentLogLikelihood(&segments[i], c, errorRate, mafs[i])?;
        }
        Ok(result)
    };
    let mut best = optimize(modelLogLikelihood, 0., 0.02, 1.0e-4, 30)?;
    for guess in [0.05, 0.1, 0.2] {
        let next = optimize(modelLogLikelihood, 0., guess, 1.0e-4, 30)?;
        if double_cmp(next.value, best.value).is_gt() {
            best = next;
        }
    }
    Ok(best.point)
}

impl<'a> ContaminationModel<'a> {
    pub(crate) fn new(sites: &'a [PileupSummary]) -> HtsResult<Self> {
        let errorRate = calculateErrorRate(sites);
        let segments = findSegments(sites)?;
        let mut mafs = vec![0.5; segments.len()];
        let mut contamination = 0.;
        for _ in 0..3 {
            for (maf, segment) in mafs.iter_mut().zip(&segments) {
                let objective = |m| segmentLogLikelihood(segment, contamination, errorRate, m);
                *maf = optimize(objective, 0.1, 0.4, 0.01, 20)?.point;
            }
            contamination = calculateContamination(errorRate, &segments, &mafs)?;
        }
        Ok(Self { contamination, errorRate, minorAlleleFractions: mafs, segments })
    }

    pub(crate) fn segmentationRecords(&self) -> impl Iterator<Item=(&str, i32, i32, f64)> {
        self.segments.iter().zip(&self.minorAlleleFractions).map(|(sites, &maf)| {
            let first = sites[0];
            (first.contig.as_str(), first.position, sites[sites.len() - 1].position, maf)
        })
    }

    fn getType(&self, genotype: usize, minMaf: f64) -> HtsResult<HashSet<(&'a str, i32)>> {
        let mut loci = HashSet::new();
        for (sites, &maf) in self.segments.iter().zip(&self.minorAlleleFractions) {
            if maf > minMaf {
                for &site in sites {
                    let p = genotypeLikelihoods(site, self.contamination, self.errorRate, maf)?;
                    if p[genotype] / p.into_iter().fold(0., |s, x| s + x) > 0.5 {
                        loci.insert((site.contig.as_str(), site.position));
                    }
                }
            }
        }
        Ok(loci)
    }

    pub(crate) fn calculateContaminationFromHoms(&self, tumor: &[PileupSummary]) -> HtsResult<(f64, f64)> {
        let tumorErrorRate = calculateErrorRate(tumor);
        let mut minMaf = 0.4;
        while minMaf > 0.20 {
            let homAlt = minMaf > 0.25;
            let loci = self.getType(if homAlt { 3 } else { 0 }, minMaf)?;
            let result = Self::calculateContamination(tumor, &loci, homAlt, tumorErrorRate);
            if !result.0.is_nan() && result.1 < result.0 * 0.2 + 0.001 {
                return Ok(result);
            }
            minMaf -= 0.04;
        }
        // UNSCRUPULOUS_HOM_REF no longer consults the threshold or the
        // genotyping sample. Every remaining iteration uses the same loci.
        let mut fractions: Vec<_> = tumor.iter().map(PileupSummary::getAltFraction)
            .filter(|&f| f < 0.15).collect();
        fractions.sort_unstable_by(f64::total_cmp);
        let cutoff = max_f64(0.1, Percentile::new(90.).unwrap().evaluate_sorted(&fractions));
        let loci = tumor.iter().filter(|site| {
            let f = site.getAltFraction();
            f < 0.15 && f <= cutoff
        }).map(|s| (s.contig.as_str(), s.position)).collect();
        let result = Self::calculateContamination(tumor, &loci, false, tumorErrorRate);
        Ok(if result.0.is_nan() { (0., 1.) } else { result })
    }

    fn calculateContamination(
        tumor: &[PileupSummary], loci: &HashSet<(&str, i32)>, homAlt: bool, tumorErrorRate: f64,
    ) -> (f64, f64) {
        // subsetSites retains all tumor observations in their original order.
        let homs: Vec<_> = tumor.iter().filter(|s| loci.contains(&(s.contig.as_str(), s.position))).collect();
        let totalDepth = homs.iter().fold(0_i64, |n, s| n.wrapping_add(i64::from(s.getTotalCount())));
        let oppositeDepth = homs.iter().fold(0_i64, |n, s| {
            n.wrapping_add(i64::from(if homAlt { s.refCount } else { s.altCount }))
        });
        let errorDepth = round_f64(totalDepth as f64 * tumorErrorRate / 3.);
        let opposite = oppositeDepth.wrapping_sub(errorDepth).max(0);
        let frequency = |s: &PileupSummary| if homAlt { 1. - s.alleleFrequency } else { s.alleleFrequency };
        let coeff1 = doubleStreamSum(homs.iter().map(|s| f64::from(s.getTotalCount()) * frequency(s)));
        let estimate = opposite as f64 / coeff1;
        let coeff2 = doubleStreamSum(homs.iter().map(|s| {
            let (f, d) = (frequency(s), f64::from(s.getTotalCount()));
            f * (1. - f) * (d * d)
        }));
        let error = |c: f64| if homs.is_empty() {
            1.
        } else {
            sqrt(coeff1 * c * (1. - c) + coeff2 * c * c) / coeff1
        };
        let upper = binarySearchFindZero(|c| c - error(c) - estimate, estimate, 1., 1.0e-6);
        let lower = binarySearchFindZero(|c| c + error(c) - estimate, 0., estimate, 1.0e-6);
        let stdError = match (upper, lower) {
            (Some(a), Some(b)) => max_f64(a - estimate, estimate - b),
            _ => error(estimate),
        };
        (min_f64(estimate, 1.), stdError)
    }
}

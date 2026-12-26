//! Estimate independent period rows. Within a row preserve both the traversal
//! order of loci and the Java loop order for pruning and equal likelihoods.
#![allow(non_snake_case)]
use crate::{
    dragstr_hyper_parameters::DragstrHyperParameters,
    dragstr_params::DragstrParams,
    dragstr_params_builder::DragstrParamsBuilder,
    failure::{Failure, HtsResult},
    math_utils_native::Log10Math,
    qual_quantizer::log10,
    queryname_sam::exception,
    stratified_dragstr_locus_cases::StratifiedDragstrLocusCases,
};
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
use rupicard_jdk::java::lang::math::{exp_f64, pow_two_f64};
use std::collections::VecDeque;

pub(crate) struct DragstrParametersEstimator<'a> {
    hyperParameters: &'a DragstrHyperParameters,
    minGpIndexByPeriod: Vec<usize>,
    log10PCorrectPerPosition: Vec<f64>,
    priors: Vec<[f64; 3]>,
    log10OneHalf: f64,
}
const MATH: Log10Math = Log10Math {
    exp: exp_f64,
    log10,
    pow10: probability_pow10,
    factorialLog: commons_math::combinatorics::factorial_log,
};
// Preserve the x86 JDK logarithm on the branch using expm1. The
// shared implementation uses the platform logarithm on this branch.
fn log10OneMinusPow10(a: f64, exp: fn(f64) -> f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    if a < 0.0 {
        let b = a * std::f64::consts::LN_10;
        if b >= -std::f64::consts::LN_2 {
            return rupicard_jdk::java::lang::math::log_with_reciprocal(
                -expm1Negative(b),
                crate::math_utils_native::reciprocalEstimate,
            ) * (1.0 / std::f64::consts::LN_10);
        }
    }
    crate::math_utils_native::log10OneMinusPow10(a, exp)
}
// Math.expm1 for the only interval used below, -ln(2) <= x < 0.
// The fdlibm s_expm1.c rational approximation needs at most one reduction here.
//
// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
//
// Developed at SunPro, a Sun Microsystems, Inc. business.
// Permission to use, copy, modify, and distribute this
// software is freely granted, provided that this notice
// is preserved.
fn expm1Negative(x: f64) -> f64 {
    debug_assert!((-std::f64::consts::LN_2..0.0).contains(&x));
    let high = x.abs().to_bits() >> 32;
    if high < 0x3c90_0000 {
        return x;
    }
    let reduce = high > 0x3fd6_2e42;
    let (r, carry) = if reduce {
        let upper = x + f64::from_bits(0x3fe62e42fee00000);
        let lower = f64::from_bits(0x3dea39ef35793c76);
        let sum = upper + lower;
        (sum, (upper - sum) + lower)
    } else {
        (x, 0.0)
    };
    let half = r * 0.5;
    let square = half * r;
    let q1 = f64::from_bits(0xbfa11111111110f4);
    let q2 = f64::from_bits(0x3f5a01a019fe5585);
    let q3 = f64::from_bits(0xbf14ce199eaadbb7);
    let q4 = f64::from_bits(0x3ed0cfca86e65239);
    let q5 = f64::from_bits(0xbe8afdb76e09c32d);
    let poly = 1.0 + square * (q1 + square * (q2 + square * (q3 + square * (q4 + square * q5))));
    let t = 3.0 - poly * half;
    let tail = square * ((poly - t) / (6.0 - r * t));
    if reduce {
        let error = (r * (tail - carry) - carry) - square;
        0.5 * (r - error) - 0.5
    } else {
        r - (r * tail - square)
    }
}
fn bounds(index: isize, len: usize) -> Failure {
    exception(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {len}"),
    )
}
impl<'a> DragstrParametersEstimator<'a> {
    pub(crate) fn new(h: &'a DragstrHyperParameters) -> HtsResult<Self> {
        let phredGpValues = h.phredGpValues.toDoubleArray();
        let phredApiValues = h.phredApiValues.toDoubleArray();
        let log10OneHalf = log10(0.5);
        let log10PCorrectPerPosition = phredGpValues
            .iter()
            .map(|&gp| log10OneMinusPow10(-log10OneHalf + (-0.1 * gp), exp_f64))
            .collect();
        let mut minGpIndexByPeriod = Vec::with_capacity(h.maxPeriod);
        for period in 1..=h.maxPeriod {
            let gpMin = (-10.0
                * log10(1.0 - pow_two_f64(-(1.0 / (h.maxRepeatLength * period) as f64) / 2.0)))
            .ceil();
            // Arrays.binarySearch, including the previous-index comparison against API.
            let (mut low, mut high) = (0, phredGpValues.len());
            while low < high {
                let mid = low + (high - low - 1) / 2;
                if phredGpValues[mid] < gpMin {
                    low = mid + 1;
                } else if phredGpValues[mid] > gpMin {
                    high = mid;
                } else {
                    low = mid;
                    break;
                }
            }
            if low > 0 && phredGpValues.get(low) != Some(&gpMin) {
                let previous = phredApiValues
                    .get(low - 1)
                    .ok_or_else(|| bounds((low - 1) as isize, phredApiValues.len()))?;
                if (gpMin - previous).abs() < 0.001 {
                    low -= 1;
                }
            }
            minGpIndexByPeriod.push(low);
        }
        let log10HetOverHomVar = log10(h.hetToHomRatio);
        let maxLog10PHet = log10HetOverHomVar - log10(1.0 + h.hetToHomRatio);
        let priors = phredApiValues
            .iter()
            .map(|&api| {
                let het = rupicard_jdk::java::lang::math::min_f64(-0.1 * api, maxLog10PHet);
                let homVar = het - log10HetOverHomVar;
                let homRef = log10OneMinusPow10(MATH.log10SumLog10Pair(het, homVar), exp_f64);
                [homRef, het, homVar]
            })
            .collect();
        Ok(Self {
            hyperParameters: h,
            minGpIndexByPeriod,
            log10PCorrectPerPosition,
            priors,
            log10OneHalf,
        })
    }
    pub(crate) fn estimate(&self, cases: &StratifiedDragstrLocusCases) -> HtsResult<DragstrParams> {
        let h = self.hyperParameters;
        let rows = std::thread::scope(|scope| -> HtsResult<Vec<_>> {
            let jobs = (1..=h.maxPeriod)
                .map(|p| scope.spawn(move || self.estimatePeriod(p, cases)))
                .collect::<Vec<_>>();
            jobs.into_iter()
                .map(|t| {
                    t.join()
                        .map_err(|_| Failure(3, "DRAGstr estimation worker failed".into()))?
                })
                .collect()
        })?;
        DragstrParamsBuilder::make(rows, &h.phredGopValues)
    }
    fn estimatePeriod(
        &self,
        period: usize,
        cases: &StratifiedDragstrLocusCases,
    ) -> HtsResult<DragstrParamsBuilder> {
        let h = self.hyperParameters;
        let repeats = h.maxRepeatLength;
        let mut destination = DragstrParamsBuilder::new(repeats);
        let mut accum = 0;
        let mut left = 0;
        while left < repeats {
            left += 1;
            accum += cases.get(period, left).cases.len();
            if accum >= h.minLociCount {
                break;
            }
        }
        accum = 0;
        let mut right = repeats;
        while right > 1 {
            right -= 1;
            accum += cases.get(period, right).cases.len();
            if accum >= h.minLociCount {
                break;
            }
        }
        let mut pending = VecDeque::new();
        if right >= left {
            pending.push_back((1, left));
            for i in left + 1..=right {
                pending.push_back((i, i));
            }
            pending.push_back((right + 1, repeats));
        } else {
            pending.push_back((1, repeats));
        }

        let first = self.minGpIndexByPeriod[period - 1];
        if (self.log10PCorrectPerPosition.len() - first) * repeats > 1_000_000 {
            return Err(Failure(
                69,
                "Unsupported oversized DRAGstr likelihood grid.".into(),
            ));
        }
        let probabilities = self.log10PCorrectPerPosition[first..]
            .iter()
            .map(|&correct| {
                (1..=repeats)
                    .map(|r| {
                        let log10PCorrect = (period * r) as f64 * correct;
                        (log10OneMinusPow10(log10PCorrect, exp_f64), log10PCorrect)
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut done: Vec<(usize, usize)> = Vec::new();
        while let Some(next) = pending.pop_front() {
            self.estimatePeriodRepeatInterval(
                period,
                next,
                &mut destination,
                cases,
                &probabilities,
            )?;
            if let Some(&(start, end)) = done.last() {
                if !(destination.gp[end - 1] >= destination.gp[next.0 - 1]
                    && destination.api[end - 1] + h.apiMonothresh as f64
                        >= destination.api[next.0 - 1])
                {
                    done.pop();
                    pending.push_front((start, next.1));
                    continue;
                }
            }
            done.push(next);
        }
        Ok(destination)
    }
    fn estimatePeriodRepeatInterval(
        &self,
        period: usize,
        range: (usize, usize),
        builder: &mut DragstrParamsBuilder,
        cases: &StratifiedDragstrLocusCases,
        probabilities: &[Vec<(f64, f64)>],
    ) -> HtsResult<()> {
        let gp = self.hyperParameters.phredGpValues.toDoubleArray();
        let api = self.hyperParameters.phredApiValues.toDoubleArray();
        let mut best = None;
        let mut maxLog10Prob = f64::NEG_INFINITY;
        for (i, &priors) in self.priors.iter().enumerate() {
            'gp_for: for (j, values) in probabilities.iter().enumerate() {
                let mut log10ProbAccumulator = 0.0;
                for r in range.0..=range.1 {
                    let (err, correct) = values[r - 1];
                    for c in &cases.get(period, r).cases {
                        log10ProbAccumulator +=
                            self.log10ProbFunc(c.depth, c.indels, err, correct, priors);
                        if log10ProbAccumulator < maxLog10Prob {
                            continue 'gp_for;
                        }
                    }
                }
                if log10ProbAccumulator > maxLog10Prob {
                    best = Some((j + self.minGpIndexByPeriod[period - 1], i));
                    maxLog10Prob = log10ProbAccumulator;
                }
            }
        }
        let (j, i) = best.ok_or_else(|| bounds(-1, gp.len()))?;
        builder.set(range, gp[j], 10.0 / period as f64, api[i]);
        Ok(())
    }
    fn log10ProbFunc(
        &self,
        n: i32,
        k: i32,
        error: f64,
        correct: f64,
        [homRef, het, homVar]: [f64; 3],
    ) -> f64 {
        let a = homRef + k as f64 * error + (n - k) as f64 * correct;
        let b = het + n as f64 * self.log10OneHalf;
        let c = if n == k { homVar } else { f64::NEG_INFINITY };
        // MathUtils.log10SumLog10(double,double,double) has a distinct order for ties.
        let (max, x, y) = if a >= b && a >= c {
            (a, b, c)
        } else if b >= c {
            (b, a, c)
        } else {
            (c, a, b)
        };
        let term = |x: f64| {
            if x - max <= -16.0 {
                0.0
            } else {
                probability_pow10(x - max)
            }
        };
        max + log10(1.0 + term(x) + term(y))
    }
}

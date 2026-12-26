//! Greedy adjacent merges with the original left-to-right penalty accumulation.
#![allow(non_snake_case)]
use crate::quality_utils_bqsr::ERROR_PROB;
use rupicard_jdk::java::lang::math;
pub(crate) fn log10(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        math::log10_with_reciprocal(x, crate::math_utils_native::reciprocalEstimate)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.log10()
    }
}
struct QualInterval {
    start: usize,
    end: usize,
    observations: i64,
    errors: i64,
    children: Option<Box<(Self, Self)>>,
}
impl QualInterval {
    fn getErrorRate(&self) -> f64 {
        if self.children.is_none() {
            ERROR_PROB[self.start]
        } else if self.observations == 0 {
            0.0
        } else {
            self.errors.wrapping_add(1) as f64 / self.observations.wrapping_add(1) as f64
        }
    }
    fn getQual(&self) -> u8 {
        if self.children.is_none() {
            return self.start as u8;
        }
        let p = self.getErrorRate();
        // QualityUtils stores Math.round's long in a double before the
        // narrowing conversion. With zero error, +infinity is capped at Q93.
        if p == 0.0 {
            return 93;
        }
        ((math::round_f64(-10.0 * log10(p)) as f64) as i32).clamp(1, 93) as u8
    }
    fn calcPenalty(&self, global: f64) -> f64 {
        if global == 0.0 {
            return 0.0;
        }
        if let Some(pair) = &self.children {
            pair.0.calcPenalty(global) + pair.1.calcPenalty(global)
        } else if self.end <= 6 {
            0.0
        } else {
            (log10(self.getErrorRate()) - log10(global)).abs() * self.observations as f64
        }
    }
    fn mergedPenalty(&self, right: &Self) -> f64 {
        let n = self.observations.wrapping_add(right.observations);
        let e = self.errors.wrapping_add(right.errors);
        let global = if n == 0 {
            0.0
        } else {
            e.wrapping_add(1) as f64 / n.wrapping_add(1) as f64
        };
        self.calcPenalty(global) + right.calcPenalty(global)
    }
    fn merge(self, right: Self) -> Self {
        Self {
            start: self.start,
            end: right.end,
            observations: self.observations.wrapping_add(right.observations),
            errors: self.errors.wrapping_add(right.errors),
            children: Some(Box::new((self, right))),
        }
    }
}
pub(crate) fn quantize(counts: &[i64; 94], levels: usize) -> [u8; 94] {
    debug_assert!(levels > 0);
    let mut intervals = counts
        .iter()
        .copied()
        .enumerate()
        .map(|(q, n)| QualInterval {
            start: q,
            end: q,
            observations: n,
            errors: (math::floor_f64(n as f64 * ERROR_PROB[q]) as i32) as i64,
            children: None,
        })
        .collect::<Vec<_>>();
    while intervals.len() > levels {
        let mut best = 0;
        let mut min = f64::INFINITY;
        for (i, pair) in intervals.windows(2).enumerate() {
            let penalty = pair[0].mergedPenalty(&pair[1]);
            if penalty < min {
                best = i;
                min = penalty;
            }
        }
        let right = intervals.remove(best + 1);
        let left = intervals.remove(best);
        intervals.insert(best, left.merge(right));
    }
    let mut result = [0; 94];
    for interval in intervals {
        result[interval.start..=interval.end].fill(interval.getQual());
    }
    result
}

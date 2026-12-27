//! Integer histogram with a separate overflow bin and single-precision CDF.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

pub(crate) struct IntHistogram {
    counts: Vec<i64>,
    totalObservations: i64,
}
impl IntHistogram {
    pub(crate) fn getTotalObservations(&self) -> i64 {
        self.totalObservations
    }
    pub(crate) fn clear(&mut self) {
        self.counts.fill(0);
        self.totalObservations = 0;
    }
    pub(crate) fn addObservations(&mut self, other: &Self) {
        debug_assert_eq!(self.counts.len(), other.counts.len());
        for (a, b) in self.counts.iter_mut().zip(&other.counts) {
            *a += *b;
        }
        self.totalObservations += other.totalObservations;
    }
    pub(crate) fn new(maxTrackedValue: usize) -> Self {
        Self {
            counts: vec![0; maxTrackedValue + 2],
            totalObservations: 0,
        }
    }
    pub(crate) fn addObservation(&mut self, observedValue: i32) -> HtsResult<()> {
        if observedValue < 0 {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: observedValue must be non-negative".into(),
            ));
        }
        let bin = (observedValue as usize).min(self.counts.len() - 1);
        self.counts[bin] += 1;
        self.totalObservations += 1;
        Ok(())
    }
    // IntHistogram.addObservations(int, long), distinct from the
    // addObservations(IntHistogram) overload.
    pub(crate) fn addFrequency(&mut self, value: usize, n: i64) -> HtsResult<()> {
        if n < 0 {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: nObservations must be non-negative".into(),
            ));
        }
        let bin = value.min(self.counts.len() - 1);
        self.counts[bin] = self.counts[bin].wrapping_add(n);
        self.totalObservations = self.totalObservations.wrapping_add(n);
        Ok(())
    }
    pub(crate) fn getNObservations(&self, value: usize) -> HtsResult<i64> {
        self.counts.get(value).copied().ok_or_else(|| Failure(3,
            "java.lang.IllegalArgumentException: observedValue must be non-negative, and no more than 1 greater than the maximum tracked observed value".into()))
    }
    pub(crate) fn empiricalDistribution(&self, smoothing: i32) -> HtsResult<EmpiricalDistribution> {
        if smoothing < 0 {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: the smoothing must be zero or positive".into(),
            ));
        }
        // The overflow bin contributes neither counts nor prior mass.
        let mut counts = self.counts[..self.counts.len() - 1].to_vec();
        let mut cumulativeCounts = Vec::with_capacity(counts.len());
        let mut totalCounts = 0.;
        let mut sum = 0.;
        let mut sqSum = 0.;
        for (i, count) in counts.iter_mut().enumerate() {
            let i = i as i64;
            *count = count.wrapping_add(i64::from(smoothing));
            let weighted = count.wrapping_mul(i);
            sum += weighted as f64;
            sqSum += weighted.wrapping_mul(i) as f64;
            totalCounts += *count as f64;
            cumulativeCounts.push(totalCounts);
        }
        let mean = sum / totalCounts;
        Ok(EmpiricalDistribution {
            counts,
            cumulativeCounts,
            smoothing,
            inverseTotalCounts: 1. / totalCounts,
            mean,
            variance: sqSum / totalCounts - mean * mean,
        })
    }
    pub(crate) fn getCDF(self) -> CDF {
        let mut sum = 0i64;
        let cdfFractions = self
            .counts
            .into_iter()
            .map(|count| {
                sum += count;
                sum as f32 / self.totalObservations as f32
            })
            .collect();
        CDF {
            cdfFractions,
            nCounts: self.totalObservations,
        }
    }
}

pub(crate) struct EmpiricalDistribution {
    counts: Vec<i64>,
    cumulativeCounts: Vec<f64>,
    smoothing: i32,
    inverseTotalCounts: f64,
    pub(crate) mean: f64,
    pub(crate) variance: f64,
}
impl EmpiricalDistribution {
    pub(crate) fn probability(&self, x: i32) -> f64 {
        if x < 0 {
            return 0.;
        }
        let n = self.counts.get(x as usize).copied().unwrap_or(i64::from(self.smoothing));
        n as f64 * self.inverseTotalCounts
    }
    pub(crate) fn cumulativeProbability(&self, x: i32) -> f64 {
        if x < 0 {
            return 0.;
        }
        self.cumulativeCounts.get(x as usize).map_or(1., |n| n * self.inverseTotalCounts)
    }
}

pub(crate) struct CDF {
    pub(crate) cdfFractions: Vec<f32>,
    pub(crate) nCounts: i64,
}
impl CDF {
    pub(crate) fn createEmptyHistogram(&self) -> IntHistogram {
        IntHistogram::new(self.cdfFractions.len() - 2)
    }
    pub(crate) fn popStat(&self, fraction: f32) -> i32 {
        self.internalPopStat(fraction)
    }
    pub(crate) fn isDifferentByKSStatistic(
        &self,
        sample: &IntHistogram,
        significance: f32,
    ) -> bool {
        let counts = &sample.counts;
        debug_assert_eq!(self.cdfFractions.len(), counts.len());
        let m = sample.totalObservations;
        debug_assert!(m > 0);
        let alpha = f64::from(significance) / 2.;
        #[cfg(target_arch = "x86_64")]
        let log = rupicard_jdk::java::lang::math::log_with_reciprocal(
            alpha,
            crate::math_utils_native::reciprocalEstimate,
        );
        #[cfg(not(target_arch = "x86_64"))]
        let log = commons_math::special::natural_log(alpha);
        let cOfAlpha = rupicard_jdk::java::lang::math::sqrt(-0.5 * log);
        let significantDiff = (cOfAlpha
            * rupicard_jdk::java::lang::math::sqrt(
                (self.nCounts + m) as f64 / self.nCounts as f64 / m as f64,
            )) as f32;
        let trackedTotal = m - counts[counts.len() - 1];
        let mut sum = 0i64;
        let mut curVal = 0f32;
        let mut prevZero = false;
        for (idx, &val) in counts.iter().enumerate() {
            if sum >= trackedTotal {
                break;
            }
            if val == 0 {
                prevZero = true;
                continue;
            }
            if prevZero && (self.cdfFractions[idx - 1] - curVal).abs() >= significantDiff {
                return true;
            }
            prevZero = false;
            sum += val;
            curVal = sum as f32 / m as f32;
            if (self.cdfFractions[idx] - curVal).abs() >= significantDiff {
                return true;
            }
        }
        false
    }
    // Arrays.binarySearch on float[] returns its first midpoint match,
    // including in a run of identical cumulative probabilities.
    fn internalPopStat(&self, fraction: f32) -> i32 {
        let (mut low, mut high) = (0i32, self.cdfFractions.len() as i32 - 1);
        while low <= high {
            let mid = low + (high - low) / 2;
            let value = self.cdfFractions[mid as usize];
            if value < fraction {
                low = mid + 1;
            } else if value == fraction {
                return mid;
            } else {
                high = mid - 1;
            }
        }
        low
    }
    pub(crate) fn median(&self) -> i32 {
        self.internalPopStat(0.5)
    }
    pub(crate) fn leftMedianDeviation(&self, median: i32) -> i32 {
        median - self.internalPopStat(0.25)
    }
    pub(crate) fn rightMedianDeviation(&self, median: i32) -> i32 {
        self.internalPopStat(0.75) - median
    }
}

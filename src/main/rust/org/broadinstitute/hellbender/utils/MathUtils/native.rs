//! MathUtils reductions used by native genotyping. The caller supplies the
//! scalar implementation so one calculation uses the same arithmetic throughout.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

/// Destructive selection on a nonempty scratch buffer. Every pair of
/// Java ints has an exactly representable half-sum in double precision.
/// Round ties toward positive infinity, including negative half-integers.
pub(crate) fn roundedIntegerMedian(values: &mut [i32]) -> i32 {
    let n = values.len();
    let (left, high, _) = values.select_nth_unstable(n / 2);
    if n % 2 == 1 {
        *high
    } else {
        let low = *left.iter().max().expect("lower median");
        (i64::from(low) + i64::from(*high) + 1).div_euclid(2) as i32
    }
}

/// Keep the two sums and the log-to-log10 conversion in MathUtils order.
#[cfg(feature = "gkl-bgzf")]
pub(crate) fn dirichletMultinomial(params: &[f64], counts: &[i32]) -> HtsResult<f64> {
    use commons_math::special::log_gamma;
    if params.len() != counts.len() {
        return Err(Failure(3,"java.lang.IllegalArgumentException: The number of dirichlet parameters must match the number of categories".into()));
    }
    let dirichletSum = params.iter().fold(0.0, |sum, x| sum + x);
    let countSum = counts.iter().fold(0i32, |sum, &x| sum.wrapping_add(x));
    let base = log_gamma(f64::from(countSum.wrapping_add(1))) + log_gamma(dirichletSum)
        - log_gamma(dirichletSum + f64::from(countSum));
    let mut terms = 0.0;
    for (&n, &param) in counts.iter().zip(params) {
        terms += log_gamma(f64::from(n) + param)
            - log_gamma(param)
            - log_gamma(f64::from(n.wrapping_add(1)));
    }
    // MathUtils.LOG10_E = Math.log10(Math.E).
    Ok((base + terms) * std::f64::consts::LOG10_E)
}

/// The reciprocal of the rounded ln(10) differs from a rounded log10(e).
pub fn log10OneMinusPow10(a: f64, exp: fn(f64) -> f64) -> f64 {
    use std::f64::consts::LN_10;
    if a > 0.0 {
        return f64::NAN;
    }
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    crate::natural_log_utils_native::log1mexp(a * LN_10, exp) * (1.0 / LN_10)
}

#[derive(Clone, Copy)]
pub struct Log10Math {
    pub exp: fn(f64) -> f64,
    pub log10: fn(f64) -> f64,
    pub pow10: fn(f64) -> f64,
    pub factorialLog: fn(u32) -> f64,
}

#[cfg(target_arch = "x86_64")]
pub use crate::genotype_math::reciprocal_estimate as reciprocalEstimate;

// 10^-16 is strictly below half an ulp at 1 (2^-53), even allowing one
// ulp of error in pow. The running sum starts at 1 and can only grow.
// Each discarded addend would round away individually, in original order.
const INVISIBLE_LOG10_TERM: f64 = -16.0;

impl Log10Math {
    pub fn log10SumLog10(&self, values: &[f64]) -> HtsResult<f64> {
        if values.is_empty() {
            return Ok(f64::NEG_INFINITY);
        }
        let mut first = 0;
        for i in 1..values.len() {
            if values[i] > values[first] {
                first = i;
            }
        }
        let max = values[first];
        if max == f64::NEG_INFINITY {
            return Ok(max);
        }
        let mut sum = 1.0;
        for (i, &value) in values.iter().enumerate() {
            if i != first && value != f64::NEG_INFINITY {
                let delta = value - max;
                if delta <= INVISIBLE_LOG10_TERM {
                    continue;
                }
                sum += (self.pow10)(delta);
            }
        }
        if !sum.is_finite() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: log10 p: Values must be non-infinite and non-NAN".into()));
        }
        Ok(max + if sum == 1.0 { 0.0 } else { (self.log10)(sum) })
    }

    // Preserve the two-argument overload even for two negative infinities.
    pub fn log10SumLog10Pair(&self, a: f64, b: f64) -> f64 {
        let (hi, lo) = if a > b { (a, b) } else { (b, a) };
        let delta = lo - hi;
        if delta <= INVISIBLE_LOG10_TERM {
            // Adding log10(1) also preserves Java's handling of negative zero.
            return hi + 0.0;
        }
        hi + (self.log10)(1.0 + (self.pow10)(delta))
    }

    /// This overload chooses the first maximum and adds the other terms
    /// in the original argument order, including for tied values.
    pub fn log10SumLog10Triple(&self, a: f64, b: f64, c: f64) -> f64 {
        let (max, x, y) = if a >= b && a >= c {
            (a, b, c)
        } else if b >= c {
            (b, a, c)
        } else {
            (c, a, b)
        };
        max + (self.log10)(1.0 + (self.pow10)(x - max) + (self.pow10)(y - max))
    }

    pub fn normalizeLog10(&self, values: &mut [f64]) -> HtsResult<()> {
        let sum = self.log10SumLog10(values)?;
        for value in values {
            *value -= sum;
        }
        Ok(())
    }
}

#[allow(non_snake_case)]
pub(crate) fn sampleIndicesWithoutReplacement(
    random: &mut commons_math::random::Well19937c,
    n: i32,
    k: i32,
) -> crate::failure::HtsResult<Vec<i32>> {
    use crate::genotype_math::grouped;
    use commons_math::{error::MathError, random::RandomGenerator};
    random.next_permutation(n, k).map_err(|e| {
        // Keep RandomDataGenerator's validation order and the original
        // spelling of PERMUTATION_EXCEEDS_N in Commons Math 3.5.
        let diagnostic = match e {
            MathError::SampleTooLarge => format!(
                "org.apache.commons.math3.exception.NumberIsTooLargeException: permutation size ({}) exceeds permuation domain ({})",
                grouped(k), grouped(n)
            ),
            // The pinned JAR uses PERMUTATION_SIZE (no closing parenthesis),
            // not NOT_POSITIVE_PERMUTATION, for a nonpositive k.
            MathError::NonPositiveSize => format!(
                "org.apache.commons.math3.exception.NotStrictlyPositiveException: permutation size ({}",
                grouped(k)
            ),
            other => other.to_string(),
        };
        crate::failure::Failure(3, diagnostic)
    })
}

/// The two-value overload of MathUtils.approximateLog10SumLog10.
/// Its Jacobian correction uses fastRound(difference / step) with the
/// precomputed reciprocal of the step. No interpolation is performed.
#[inline]
pub fn approximateLog10SumLog10(a: f64, b: f64) -> f64 {
    const TABLE_STEP: f64 = 0.0001;
    const INV_STEP: f64 = 1.0 / TABLE_STEP;
    static CACHE: std::sync::LazyLock<Vec<f64>> = std::sync::LazyLock::new(|| {
        use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
        (0..=80000).map(|k| {
            crate::qual_quantizer::log10(1.0 + probability_pow10(f64::from(-k) * TABLE_STEP))
        }).collect()
    });
    let (small, large) = if a > b { (b, a) } else { (a, b) };
    if small == f64::NEG_INFINITY {
        return large;
    }
    let diff = large - small;
    large + if diff < 8.0 {
        CACHE[(diff * INV_STEP + 0.5) as usize]
    } else {
        0.0
    }
}

// MathUtils.normalizeSumToOne preserves input order, and the all-zero
// case produces NaN for each entry, just as division by zero does in Java.
pub(crate) fn normalizeSumToOne(values: &mut [f64]) -> crate::failure::HtsResult<()> {
    let sum = values.iter().fold(0., |a, b| a + b);
    if !(sum >= 0.) {
        return Err(crate::queryname_sam::exception("java.lang.IllegalArgumentException", format!(
            "Values in probability array sum to a negative number {}",
            rupicard_jdk::java::lang::double::toString(sum)
        )));
    }
    for v in values { *v /= sum; }
    Ok(())
}

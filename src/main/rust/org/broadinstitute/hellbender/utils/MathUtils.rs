//! GATK MathUtils.log10SumLog10 and approximateLog10SumLog10 for scalar PairHMM rows.

#[cfg(feature = "jdk-math")]
use crate::pairhmm::{jdk_math::JdkMath, Log10Mode};
#[cfg(feature = "jdk-math")]
use std::sync::OnceLock;

/// The double-array overload adds in encounter order, starting at positive zero.
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn sum(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |sum, value| sum + value)
}

/// GATK's Jacobian lookup table and the JVM used to compute its entries.
#[cfg(feature = "jdk-math")]
pub struct Log10Math<'vm> {
    pub(crate) ops: JdkMath<'vm>,
    table: OnceLock<Vec<f64>>,
}

#[cfg(feature = "jdk-math")]
impl<'vm> Log10Math<'vm> {
    pub const fn new(ops: JdkMath<'vm>) -> Self {
        Self {
            ops,
            table: OnceLock::new(),
        }
    }

    pub(super) fn jacobian_correction(&self, delta: f64) -> f64 {
        if delta >= 8.0 {
            return 0.0;
        }
        let table = self.table.get_or_init(|| {
            (0..=80000)
                .map(|i| self.ops.log10(1.0 + self.ops.pow10(-(i as f64) * 0.0001)))
                .collect()
        });
        table[(delta * 10000.0 + 0.5) as usize]
    }

    /// The two-value MathUtils overload used for a biallelic genotype.
    #[allow(non_snake_case)]
    pub(crate) fn approximateLog10SumLog10(&self, a: f64, b: f64) -> f64 {
        let (small, large) = if a > b { (b, a) } else { (a, b) };
        if small == f64::NEG_INFINITY {
            return large;
        }
        let difference = large - small;
        large
            + if difference < 8.0 {
                self.jacobian_correction(difference)
            } else {
                0.0
            }
    }

    pub(super) fn sum(&self, mode: Log10Mode, values: &[f64]) -> f64 {
        let mut largest = 0;
        for i in 1..values.len() {
            if values[i] > values[largest] {
                largest = i;
            }
        }
        let max = values[largest];
        if max == f64::NEG_INFINITY {
            return max;
        }

        let others = values
            .iter()
            .enumerate()
            .filter(|&(i, &v)| i != largest && v != f64::NEG_INFINITY);
        match mode {
            Log10Mode::Exact => {
                let scaled = others.fold(1.0, |sum, (_, v)| sum + self.ops.pow10(v - max));
                max + if scaled != 1.0 {
                    self.ops.log10(scaled)
                } else {
                    0.0
                }
            }
            Log10Mode::Original => {
                others.fold(max, |sum, (_, v)| sum + self.jacobian_correction(sum - v))
            }
        }
    }
}

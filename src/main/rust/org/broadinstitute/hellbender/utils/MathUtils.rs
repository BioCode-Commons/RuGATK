//! GATK MathUtils.log10SumLog10 and approximateLog10SumLog10 for scalar PairHMM rows.

use super::Log10Mode;
use std::sync::OnceLock;

#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
#[path = "FdLibmLog10.rs"]
mod fdlibm;
#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
fn native_log10(x: f64) -> f64 {
    fdlibm::log10(x)
}

// This native x86 implementation improves agreement with HotSpot on Sphere.
// The strict compatibility check selects the explicit JDK backend.
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
fn native_log10(x: f64) -> f64 {
    libm::log10(x)
}

#[cfg(not(any(
    all(target_os = "linux", target_arch = "x86_64"),
    all(target_os = "macos", target_arch = "aarch64")
)))]
fn native_log10(x: f64) -> f64 {
    x.log10()
}

// OpenJDK 17 on AArch64 macOS uses fdlibm power rounding. Darwin's
// system pow differs in the final bit for exponents seen in real reads.
#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
fn native_pow10(exponent: f64) -> f64 {
    libm::pow(10.0, exponent)
}

#[cfg(not(all(target_os = "macos", target_arch = "aarch64")))]
fn native_pow10(exponent: f64) -> f64 {
    10.0_f64.powf(exponent)
}

/// Elementary floating-point operations used by the Rust dynamic program.
pub trait ElementaryMath {
    fn pow10(&self, x: f64) -> f64;
    fn log10(&self, x: f64) -> f64;
    fn log1p(&self, x: f64) -> f64;
    fn check(&self) -> Result<(), &'static str> {
        Ok(())
    }
}

pub struct NativeMath;

impl ElementaryMath for NativeMath {
    fn pow10(&self, x: f64) -> f64 {
        native_pow10(x)
    }
    fn log10(&self, x: f64) -> f64 {
        native_log10(x)
    }
    fn log1p(&self, x: f64) -> f64 {
        x.ln_1p()
    }
}

/// Reusable lookup table tied to the same elementary functions as the scorer.
pub struct Log10Math<M> {
    pub(super) ops: M,
    table: OnceLock<Vec<f64>>,
}

impl<M: ElementaryMath> Log10Math<M> {
    pub const fn new(ops: M) -> Self {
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
                max + self.ops.log10(scaled)
            }
            Log10Mode::Original => {
                others.fold(max, |sum, (_, v)| sum + self.jacobian_correction(sum - v))
            }
        }
    }
}

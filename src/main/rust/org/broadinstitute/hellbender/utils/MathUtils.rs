//! GATK MathUtils.log10SumLog10 and approximateLog10SumLog10 for scalar PairHMM rows.

use super::Log10Mode;
use std::sync::OnceLock;

// OpenJDK 17 on AArch64 macOS uses fdlibm power rounding. Darwin's
// system pow differs in the final bit for exponents seen in real reads.
#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
pub(super) fn pow10(exponent: f64) -> f64 {
    libm::pow(10.0, exponent)
}

#[cfg(not(all(target_os = "macos", target_arch = "aarch64")))]
pub(super) fn pow10(exponent: f64) -> f64 {
    10.0_f64.powf(exponent)
}

pub(super) fn jacobian_correction(delta: f64) -> f64 {
    if delta >= 8.0 {
        return 0.0;
    }
    static TABLE: OnceLock<Vec<f64>> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        (0..=80000)
            .map(|i| (1.0 + pow10(-(i as f64) * 0.0001)).log10())
            .collect()
    });
    table[(delta * 10000.0 + 0.5) as usize]
}

impl Log10Mode {
    pub(super) fn sum(self, values: &[f64]) -> f64 {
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
        match self {
            Self::Exact => {
                let scaled = others.fold(1.0, |sum, (_, v)| sum + pow10(v - max));
                max + scaled.log10()
            }
            Self::Original => others.fold(max, |sum, (_, v)| sum + jacobian_correction(sum - v)),
        }
    }
}

//! Scalar read-to-haplotype likelihoods from GATK 4.7.0.0.
//!
//! Reference: [Log10PairHMM and PairHMMModel](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/pairhmm).
//! Each call scores one prepared read against one nonempty haplotype.

#[path = "../MathUtils.rs"]
mod math_utils;
#[path = "PairHMMModel.rs"]
mod model;
#[path = "../QualityUtils.rs"]
mod quality_utils;

pub use math_utils::{ElementaryMath, Log10Math, NativeMath};
#[cfg(feature = "jdk-math")]
#[path = "JdkMath.rs"]
pub mod jdk_math;
use model::{qual_to_trans_probs_log10, Transitions};
use quality_utils::{qual_to_error_prob_log10, qual_to_prob_log10};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Log10Mode {
    /// GATK's EXACT mode, using ordinary log-sum-exp.
    Exact,
    /// GATK's ORIGINAL mode, using a quantized Jacobian logarithm.
    Original,
}

/// Per-base numeric Phred scores (already decoded from SAM/FASTQ).
#[derive(Clone, Copy, Debug)]
pub struct Qualities<'a> {
    pub base: &'a [u8],
    pub insertion: &'a [u8],
    pub deletion: &'a [u8],
    pub gap_continuation: &'a [u8],
}

#[derive(Clone, Copy)]
struct Cell {
    matched: f64,
    inserted: f64,
    deleted: f64,
}

const IMPOSSIBLE: Cell = Cell {
    matched: f64::NEG_INFINITY,
    inserted: f64::NEG_INFINITY,
    deleted: f64::NEG_INFINITY,
};

/// Returns log10 P(read | haplotype) using native floating-point operations.
/// For the verified JDK configuration, use `log10_likelihood_with_math` with
/// a `Log10Math` wrapping `jdk_math::JdkMath` (Cargo feature `jdk-math`).
///
/// Set `tristate_correction` to true for the GATK default mismatch emission.
/// Each quality slice must have the length of `read`. Gap qualities span 0–127.
/// Substitution qualities span 0–254. GATK also accepts 255 for mismatch-only
/// rows. Bases are compared as bytes, with uppercase N matching every base.
/// Computation takes O(read length × haplotype length) time and O(haplotype
/// length) space.
pub fn log10_likelihood(
    haplotype: &[u8],
    read: &[u8],
    quality: Qualities<'_>,
    mode: Log10Mode,
    tristate_correction: bool,
) -> Result<f64, &'static str> {
    static NATIVE: Log10Math<NativeMath> = Log10Math::new(NativeMath);
    log10_likelihood_with_math(haplotype, read, quality, mode, tristate_correction, &NATIVE)
}

/// Scores one read using an explicit elementary-math backend and its cache.
pub fn log10_likelihood_with_math(
    haplotype: &[u8],
    read: &[u8],
    quality: Qualities<'_>,
    mode: Log10Mode,
    tristate_correction: bool,
    math: &Log10Math<impl ElementaryMath>,
) -> Result<f64, &'static str> {
    math.ops.check()?;
    if haplotype.is_empty() {
        return Err("haplotype must contain at least one base");
    }
    for scores in [
        quality.base,
        quality.insertion,
        quality.deletion,
        quality.gap_continuation,
    ] {
        if scores.len() != read.len() {
            return Err("quality array length must equal read length");
        }
    }

    let initial = math.ops.log10(1.0 / haplotype.len() as f64);
    let mut row = vec![
        Cell {
            deleted: initial,
            ..IMPOSSIBLE
        };
        haplotype.len() + 1
    ];
    let mismatch_correction = if tristate_correction {
        math.ops.log10(3.0)
    } else {
        0.0
    };

    for (i, &read_base) in read.iter().enumerate() {
        let (ins, del, gcp) = (
            quality.insertion[i],
            quality.deletion[i],
            quality.gap_continuation[i],
        );
        let Transitions {
            insertion_open,
            deletion_open,
            gap_extend,
            gap_close,
            stay_matched,
        } = qual_to_trans_probs_log10(ins, del, gcp, math)?;
        let base_q = quality.base[i];
        let match_emission = qual_to_prob_log10(base_q, &math.ops);
        let mismatch_emission = qual_to_error_prob_log10(base_q) - mismatch_correction;

        // The row holds the preceding read position to the right of column j
        // and the current read position to its left.
        let mut diagonal = row[0];
        row[0] = IMPOSSIBLE;
        for (offset, &hap_base) in haplotype.iter().enumerate() {
            let j = offset + 1;
            let above = row[j];
            let left = row[j - 1];
            let emission = if read_base == hap_base || read_base == b'N' || hap_base == b'N' {
                if base_q == 255 {
                    return Err("quality 255 has no GATK match emission");
                }
                match_emission
            } else {
                mismatch_emission
            };
            row[j] = Cell {
                matched: emission
                    + math.sum(
                        mode,
                        &[
                            diagonal.matched + stay_matched,
                            diagonal.inserted + gap_close,
                            diagonal.deleted + gap_close,
                        ],
                    ),
                inserted: math.sum(
                    mode,
                    &[above.matched + insertion_open, above.inserted + gap_extend],
                ),
                deleted: math.sum(
                    mode,
                    &[left.matched + deletion_open, left.deleted + gap_extend],
                ),
            };
            diagonal = above;
        }
    }

    // Free haplotype suffix: sum over all final match and insertion states.
    let first = row[1];
    let result = row[2..].iter().fold(
        math.sum(mode, &[first.matched, first.inserted]),
        |total, cell| math.sum(mode, &[total, cell.matched, cell.inserted]),
    );
    math.ops.check()?;
    if result <= 0.0 {
        Ok(result)
    } else {
        Err("PairHMM produced an invalid log10 probability")
    }
}

#[cfg(test)]
#[path = "../../../../../../../test/rust/org/broadinstitute/hellbender/utils/pairhmm/PairHMMUnitTest.rs"]
mod tests;

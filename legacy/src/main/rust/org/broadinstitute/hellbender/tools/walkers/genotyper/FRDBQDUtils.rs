//! FRDBQDUtils in the DRAGEN genotyping model. A reference window contains at most
//! four consecutive bases in forward genomic order, regardless of the read strand.
#![allow(non_snake_case)]

use std::ops::Range;

const MAX_RUN: i32 = 4;
// DRAGENGenotypesModel.BQD_HOMOPOLYMER_PHRED_ADJUSTMENT_FACTOR in the pinned release.
const PHRED_ADJUSTMENT: f64 = 5.0;

pub enum Direction {
    Forward,
    Reverse,
}

impl Direction {
    /// None requests the JVM array access that raises the original exception.
    /// An empty range represents a loop with zero iterations.
    pub fn reference_window(&self, offset: i32, length: Option<i32>) -> Option<Range<i32>> {
        match self {
            Self::Forward => {
                let first = offset.wrapping_sub(1);
                if first < 0 {
                    return Some(0..0);
                }
                (first < length?).then(|| (first - (MAX_RUN - 1)).max(0)..first + 1)
            }
            Self::Reverse => {
                let first = offset.wrapping_add(1);
                let length = length?;
                if first >= length {
                    return Some(0..0);
                }
                (first >= 0).then(|| first..first.saturating_add(MAX_RUN).min(length))
            }
        }
    }
}

pub fn computeForwardHomopolymerAdjustment(window: &[i8], error_base: i8) -> f64 {
    let length = window.iter().rev().take_while(|&&base| base == error_base).count();
    PHRED_ADJUSTMENT * length as f64
}

pub fn computeReverseHomopolymerAdjustment(window: &[i8], error_base: i8) -> f64 {
    let length = window.iter().take_while(|&&base| base == error_base).count();
    PHRED_ADJUSTMENT * length as f64
}

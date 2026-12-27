//! Linear transition probabilities used by the Java LOGLESS_CACHING PDHMM.
//! Keep the Jacobian table rounding and the log/log10 round-trip.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, qual_quantizer::log10, queryname_sam::exception};
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10 as pow10;
use std::sync::LazyLock;

const MAX_QUAL: usize = 254;
const MAX_GAP: usize = i8::MAX as usize;
static ERRORS: LazyLock<[f64; MAX_QUAL + 1]> = LazyLock::new(|| {
    std::array::from_fn(|q| {
        let table = &crate::quality_utils_bqsr::ERROR_PROB;
        table
            .get(q)
            .copied()
            .unwrap_or_else(|| pow10(q as f64 / -10.0))
    })
});

pub fn qualToErrorProb(qual: u8) -> HtsResult<f64> {
    ERRORS.get(qual as usize).copied().ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {qual} out of bounds for length {}", ERRORS.len()),
        )
    })
}

pub(crate) fn matchToMatchLog10(
    i: usize,
    j: usize,
    pow10: fn(f64) -> f64,
    log10: fn(f64) -> f64,
) -> f64 {
    let a = -0.1 * i as f64;
    let b = -0.1 * j as f64;
    let diff = b - a;
    let correction = if diff < 8.0 {
        let k = (diff * 10000.0 + 0.5) as i32;
        log10(1.0 + pow10(f64::from(-k) * 0.0001))
    } else {
        0.0
    };
    (-pow10(b + correction).min(1.0)).ln_1p() * (1.0 / std::f64::consts::LN_10)
}

// qualToTransProbs rejects negative Java byte values, so only the signed
// nonnegative part of the triangular table can be reached from this path.
static MATCH: LazyLock<Vec<f64>> = LazyLock::new(|| {
    let mut table = Vec::with_capacity((MAX_GAP + 1) * (MAX_GAP + 2) / 2);
    for i in 0..=MAX_GAP {
        for j in 0..=i {
            table.push(pow10(matchToMatchLog10(i, j, pow10, log10)));
        }
    }
    table
});

#[derive(Copy, Clone, Debug, Default)]
pub struct Transitions {
    pub matchToMatch: f64,
    pub indelToMatch: f64,
    pub matchToInsertion: f64,
    pub insertionToInsertion: f64,
    pub matchToDeletion: f64,
    pub deletionToDeletion: f64,
}

pub fn qualToTransProbs(insQual: u8, delQual: u8, gcp: u8) -> HtsResult<Transitions> {
    for (val, text) in [
        (insQual, "insert quality cannot less than 0"),
        (delQual, "deletion quality cannot be less than 0"),
        (gcp, "gcp cannot be less than 0"),
    ] {
        if val > i8::MAX as u8 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("{text}: {}", val as i8),
            ));
        }
    }
    let hi = insQual.max(delQual) as usize;
    let lo = insQual.min(delQual) as usize;
    let gap = ERRORS[gcp as usize];
    Ok(Transitions {
        matchToMatch: MATCH[hi * (hi + 1) / 2 + lo],
        indelToMatch: 1.0 - gap,
        matchToInsertion: ERRORS[insQual as usize],
        insertionToInsertion: gap,
        matchToDeletion: ERRORS[delQual as usize],
        deletionToDeletion: gap,
    })
}

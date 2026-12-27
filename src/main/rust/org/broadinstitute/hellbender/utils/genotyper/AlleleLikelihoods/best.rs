//! Shared score ordering for the JNI and native likelihood matrices.
#![allow(non_snake_case)]
pub const LOG_10_INFORMATIVE_THRESHOLD: f64 = 0.2;

#[derive(Clone, Copy, Debug)]
pub struct BestAllele {
    pub allele: Option<usize>,
    pub second_best_allele: Option<usize>,
    pub likelihood: f64,
    pub secondBestLikelihood: f64,
    pub confidence: f64,
}

impl BestAllele {
    pub fn isInformative(&self) -> bool {
        // This test always uses the log10 constant, even on natural-log matrices.
        self.confidence > LOG_10_INFORMATIVE_THRESHOLD
    }
}

pub(super) fn searchBestAllele(
    rows: &[&[f64]],
    r: usize,
    reference: Option<usize>,
    threshold: f64,
    priorities: Option<&[f64]>,
) -> BestAllele {
    if rows.is_empty() {
        return BestAllele {
            allele: None,
            second_best_allele: None,
            likelihood: f64::NEG_INFINITY,
            secondBestLikelihood: f64::NEG_INFINITY,
            confidence: 0.0,
        };
    }
    let mut best = 0;
    let mut second = 0;
    let mut top = rows[0][r];
    let mut runner_up = f64::NEG_INFINITY;
    for (a, row) in rows.iter().enumerate().skip(1) {
        let candidate = row[r];
        if candidate > top {
            second = best;
            best = a;
            runner_up = top;
            top = candidate;
        } else if candidate > runner_up {
            second = a;
            runner_up = candidate;
        }
    }
    // Compare every candidate to the initial maximum even after switching
    // the winner. Re-read both selected scores only after the priority pass.
    if top - runner_up < threshold {
        if let Some(priority) = priorities {
            for (a, row) in rows.iter().enumerate() {
                if a == best || top - row[r] > threshold {
                    continue;
                }
                if priority[a] > priority[best] {
                    second = best;
                    best = a;
                } else if priority[a] > priority[second] {
                    second = a;
                }
            }
        } else if let Some(a) = reference.filter(|&a| a != best && a < rows.len()) {
            let difference = top - rows[a][r];
            if difference <= threshold || difference.is_nan() {
                second = best;
                best = a;
            }
        }
    }
    let likelihood = rows[best][r];
    let secondBestLikelihood = if second == best {
        f64::NEG_INFINITY
    } else {
        rows[second][r]
    };
    BestAllele {
        allele: Some(best),
        second_best_allele: Some(second),
        likelihood,
        secondBestLikelihood,
        confidence: if likelihood == secondBestLikelihood {
            0.0
        } else {
            likelihood - secondBestLikelihood
        },
    }
}

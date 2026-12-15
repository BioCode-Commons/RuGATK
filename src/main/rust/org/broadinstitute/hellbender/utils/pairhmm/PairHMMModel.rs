//! Transition probabilities from GATK PairHMMModel.

use super::quality_utils::{qual_to_error_prob_log10, qual_to_prob_log10};
use super::Log10Math;

pub(super) struct Transitions {
    pub(super) insertion_open: f64,
    pub(super) deletion_open: f64,
    pub(super) gap_extend: f64,
    pub(super) gap_close: f64,
    pub(super) stay_matched: f64,
}

/// GATK PairHMMModel.qualToTransProbsLog10, with shared I/D gap transitions.
pub(super) fn qual_to_trans_probs_log10(
    ins: u8,
    del: u8,
    gcp: u8,
    math: &Log10Math<'_>,
) -> Result<Transitions, &'static str> {
    if ins > 127 || del > 127 || gcp > 127 {
        return Err("gap quality exceeds the signed Java byte range");
    }
    let insertion_open = qual_to_error_prob_log10(ins);
    let deletion_open = qual_to_error_prob_log10(del);
    Ok(Transitions {
        insertion_open,
        deletion_open,
        gap_extend: qual_to_error_prob_log10(gcp),
        gap_close: qual_to_prob_log10(gcp, &math.ops),
        stay_matched: log_match_to_match(insertion_open, deletion_open, math),
    })
}

fn log_match_to_match(insertion: f64, deletion: f64, math: &Log10Math<'_>) -> f64 {
    // The transition cache uses the Jacobian table even in EXACT mode.
    let combined = insertion.max(deletion) + math.jacobian_correction((insertion - deletion).abs());
    let error = math.ops.pow10(combined).min(1.0);
    math.ops.log1p(-error) * math.ops.inv_ln10
}

#[cfg(feature = "htsjdk-jni")]
pub(super) struct ProbabilityTable {
    errors: Vec<f64>,
    matches: Vec<f64>,
}
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
impl ProbabilityTable {
    pub(super) fn new(math: &Log10Math<'_>) -> Self {
        const MAX_QUAL: usize = 254;
        let errors = (0..=MAX_QUAL)
            .map(|i| math.ops.pow10(i as f64 / -10.0))
            .collect();
        let mut matches = Vec::with_capacity((MAX_QUAL + 1) * (MAX_QUAL + 2) / 2);
        for i in 0..=MAX_QUAL {
            for j in 0..=i {
                // The Java cache round-trips through the log10 table.
                let log = log_match_to_match(-0.1 * i as f64, -0.1 * j as f64, math);
                matches.push(math.ops.pow10(log));
            }
        }
        Self { errors, matches }
    }

    pub(super) fn qualToErrorProb(&self, qual: u8) -> crate::reference_types::HtsResult<f64> {
        self.errors.get(usize::from(qual)).copied().ok_or_else(||crate::reference_types::Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {qual} out of bounds for length {}",self.errors.len())))
    }

    pub(super) fn qualToTransProbs(
        &self,
        ins: u8,
        del: u8,
        gcp: u8,
    ) -> crate::reference_types::HtsResult<Transitions> {
        for (q, msg) in [
            (ins, "insert quality cannot less than 0"),
            (del, "deletion quality cannot be less than 0"),
            (gcp, "gcp cannot be less than 0"),
        ] {
            if q > 127 {
                return Err(crate::reference_types::Failure(
                    3,
                    format!("java.lang.IllegalArgumentException: {msg}: {}", q as i8),
                ));
            }
        }
        let (hi, lo) = (usize::from(ins.max(del)), usize::from(ins.min(del)));
        let gap_extend = self.errors[usize::from(gcp)];
        Ok(Transitions {
            insertion_open: self.errors[usize::from(ins)],
            deletion_open: self.errors[usize::from(del)],
            gap_extend,
            gap_close: 1.0 - gap_extend,
            stay_matched: self.matches[hi * (hi + 1) / 2 + lo],
        })
    }
}

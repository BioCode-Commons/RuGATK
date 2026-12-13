//! Transition probabilities from GATK PairHMMModel.

use super::quality_utils::{qual_to_error_prob_log10, qual_to_prob_log10};
use super::{ElementaryMath, Log10Math};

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
    math: &Log10Math<impl ElementaryMath>,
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

fn log_match_to_match(insertion: f64, deletion: f64, math: &Log10Math<impl ElementaryMath>) -> f64 {
    // The transition cache uses the Jacobian table even in EXACT mode.
    let combined = insertion.max(deletion) + math.jacobian_correction((insertion - deletion).abs());
    let error = math.ops.pow10(combined).min(1.0);
    math.ops.log1p(-error) * (1.0 / std::f64::consts::LN_10)
}

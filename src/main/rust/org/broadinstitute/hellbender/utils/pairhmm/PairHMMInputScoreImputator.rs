//! Keep the input borrowed until the last requested array has been read.
use crate::pairhmm_input_score_imputation::PairHMMInputScoreImputation;
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub trait PairHMMInputScoreImputator {
    fn impute<'a>(&self, read: &'a SAMRecord) -> impl PairHMMInputScoreImputation + 'a;
}

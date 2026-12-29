#![allow(non_snake_case)]
use crate::{
    pairhmm_input_score_imputation::PairHMMInputScoreImputation,
    pairhmm_input_score_imputator::PairHMMInputScoreImputator,
    failure::HtsResult,
    read_utils_native::{getBaseDeletionQualities, getBaseInsertionQualities},
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

#[derive(Clone, Copy)]
pub struct StandardPairHMMInputScoreImputator {
    constantGCP: i8,
}

impl StandardPairHMMInputScoreImputator {
    pub fn newInstance(constantGCP: i8) -> Self {
        Self { constantGCP }
    }

    /// The native caller already has the quality array. Carry its length
    /// into both accessors without decoding the field a second time.
    pub(crate) fn imputeWithQualityCount<'a>(
        &self,
        read: &'a SAMRecord,
        count: Option<usize>,
    ) -> impl PairHMMInputScoreImputation + 'a {
        Imputation { read, count, policy: *self }
    }
}

impl PairHMMInputScoreImputator for StandardPairHMMInputScoreImputator {
    fn impute<'a>(&self, read: &'a SAMRecord) -> impl PairHMMInputScoreImputation + 'a {
        self.imputeWithQualityCount(read, None)
    }
}

struct Imputation<'a> {
    read: &'a SAMRecord,
    count: Option<usize>,
    policy: StandardPairHMMInputScoreImputator,
}

impl PairHMMInputScoreImputation for Imputation<'_> {
    fn delOpenPenalties(&self) -> HtsResult<Vec<u8>> {
        getBaseDeletionQualities(self.read, self.count)
    }
    fn insOpenPenalties(&self) -> HtsResult<Vec<u8>> {
        getBaseInsertionQualities(self.read, self.count)
    }
    fn gapContinuationPenalties(&self) -> HtsResult<Vec<u8>> {
        let length = self.read.getReadLength();
        let size = usize::try_from(length).map_err(|_| crate::queryname_sam::exception(
            "java.lang.NegativeArraySizeException", length,
        ))?;
        Ok(vec![self.policy.constantGCP as u8; size])
    }
}

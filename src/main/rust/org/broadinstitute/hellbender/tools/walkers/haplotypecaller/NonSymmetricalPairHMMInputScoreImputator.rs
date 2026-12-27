#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::{
    pairhmm_input_score_imputation::PairHMMInputScoreImputation,
    pairhmm_input_score_imputator::{PairHMMInputScoreImputator, PairHMMRead},
    reference_types::HtsResult,
};

#[derive(Clone, Copy)]
pub struct NonSymmetricalPairHMMInputScoreImputator {
    constantGCP: i8,
    flatInsertionQual: i8,
    flatDeletionQual: i8,
}

impl NonSymmetricalPairHMMInputScoreImputator {
    pub fn newInstance(constantGCP: i8, flatInsertionQual: i8, flatDeletionQual: i8) -> Self {
        Self {
            constantGCP,
            flatInsertionQual,
            flatDeletionQual,
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
impl PairHMMInputScoreImputator for NonSymmetricalPairHMMInputScoreImputator {
    fn impute(&self, read: PairHMMRead<'_, '_>) -> impl PairHMMInputScoreImputation {
        Imputation {
            read,
            policy: *self,
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
struct Imputation<'a, 'j> {
    read: PairHMMRead<'a, 'j>,
    policy: NonSymmetricalPairHMMInputScoreImputator,
}

#[cfg(feature = "htsjdk-jni")]
impl PairHMMInputScoreImputation for Imputation<'_, '_> {
    fn delOpenPenalties(&mut self) -> HtsResult<Vec<u8>> {
        Ok(vec![
            self.policy.flatDeletionQual as u8;
            self.read.0.getBaseQualityCount()?
        ])
    }
    fn insOpenPenalties(&mut self) -> HtsResult<Vec<u8>> {
        Ok(vec![
            self.policy.flatInsertionQual as u8;
            self.read.0.getBaseQualityCount()?
        ])
    }
    fn gapContinuationPenalties(&mut self) -> HtsResult<Vec<u8>> {
        Ok(vec![
            self.policy.constantGCP as u8;
            self.read.0.getLength()?
        ])
    }
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
impl NonSymmetricalPairHMMInputScoreImputator {
    pub(crate) fn impute(
        &self,
        read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
    ) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        let count = read.getBaseQualities().unwrap_or_default().len();
        (
            vec![self.flatInsertionQual as u8; count],
            vec![self.flatDeletionQual as u8; count],
            vec![self.constantGCP as u8; read.getReadLength() as usize],
        )
    }
}

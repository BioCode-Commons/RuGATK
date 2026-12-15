#![allow(non_snake_case)]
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

impl PairHMMInputScoreImputator for NonSymmetricalPairHMMInputScoreImputator {
    fn impute(&self, read: PairHMMRead<'_, '_>) -> impl PairHMMInputScoreImputation {
        Imputation {
            read,
            policy: *self,
        }
    }
}

struct Imputation<'a, 'j> {
    read: PairHMMRead<'a, 'j>,
    policy: NonSymmetricalPairHMMInputScoreImputator,
}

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

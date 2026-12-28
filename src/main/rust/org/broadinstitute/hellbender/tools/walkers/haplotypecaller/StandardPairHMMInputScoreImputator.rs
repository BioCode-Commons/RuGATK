#![allow(non_snake_case)]
use crate::{
    pairhmm_input_score_imputation::PairHMMInputScoreImputation,
    pairhmm_input_score_imputator::{PairHMMInputScoreImputator, PairHMMRead},
    reference_types::HtsResult,
};

#[derive(Clone, Copy)]
pub struct StandardPairHMMInputScoreImputator {
    constantGCP: i8,
}

impl StandardPairHMMInputScoreImputator {
    pub fn newInstance(constantGCP: i8) -> Self {
        Self { constantGCP }
    }

    #[cfg(feature = "jdk-math")]
    pub(crate) fn constantGapContinuationPenalty(&self) -> u8 {
        self.constantGCP as u8
    }
}

impl PairHMMInputScoreImputator for StandardPairHMMInputScoreImputator {
    fn impute(&self, read: PairHMMRead<'_, '_>) -> impl PairHMMInputScoreImputation {
        Imputation {
            read,
            policy: *self,
        }
    }
}

struct Imputation<'a, 'j> {
    read: PairHMMRead<'a, 'j>,
    policy: StandardPairHMMInputScoreImputator,
}

impl PairHMMInputScoreImputation for Imputation<'_, '_> {
    fn delOpenPenalties(&mut self) -> HtsResult<Vec<u8>> {
        crate::read_utils::getBaseDeletionQualities(&mut self.read.0)
    }
    fn insOpenPenalties(&mut self) -> HtsResult<Vec<u8>> {
        crate::read_utils::getBaseInsertionQualities(&mut self.read.0)
    }
    fn gapContinuationPenalties(&mut self) -> HtsResult<Vec<u8>> {
        Ok(vec![
            self.policy.constantGCP as u8;
            self.read.0.getLength()?
        ])
    }
}

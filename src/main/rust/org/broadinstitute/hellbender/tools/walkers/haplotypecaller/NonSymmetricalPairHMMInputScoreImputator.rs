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

//! PD and ordinary PairHMM initialize the same transition and state arrays.
//! Only PD uses column masks for SNPs, ambiguous bases and deletions.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, n2_memory_pairhmm::N2MemoryPairHMM};

#[derive(Default)]
pub struct N2MemoryPDPairHMM {
    pub(crate) matrix: N2MemoryPairHMM,
    pub(crate) columnMasks: Vec<u8>,
    pub(crate) exceptionalMasks: Vec<u8>,
}

impl N2MemoryPDPairHMM {
    pub fn doNotUseTristateCorrection(&mut self) {
        self.matrix.doNotUseTristateCorrection();
    }
    pub fn initialize(&mut self, readMaxLength: i32, haplotypeMaxLength: i32) -> HtsResult<()> {
        self.matrix.initialize(readMaxLength, haplotypeMaxLength)?;
        self.columnMasks.clear();
        self.exceptionalMasks.clear();
        Ok(())
    }
}

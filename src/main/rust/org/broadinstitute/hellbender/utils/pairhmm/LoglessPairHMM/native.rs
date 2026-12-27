//! Scalar LOGLESS_CACHING scores for the ordinary GATK PairHMM. The Java
//! matrix dispatcher passes recacheReadValues=true for every pair, so it
//! never consumes the prefix index computed for the next haplotype.
#![allow(non_snake_case)]
pub use crate::n2_memory_pairhmm::{Likelihood, Read};
use crate::{
    failure::HtsResult,
    n2_memory_pairhmm::{checked, N2MemoryPairHMM, State},
    pairhmm_model_native::qualToErrorProb,
    qual_quantizer::log10,
    queryname_sam::exception,
};

const INITIAL_CONDITION: f64 = f64::from_bits(2043u64 << 52);
const TRISTATE_CORRECTION: f64 = 3.0;

pub struct LoglessPairHMM {
    memory: N2MemoryPairHMM,
    initialConditionLog10: f64,
}
impl Default for LoglessPairHMM {
    fn default() -> Self {
        Self {
            memory: N2MemoryPairHMM::default(),
            initialConditionLog10: log10(INITIAL_CONDITION),
        }
    }
}
impl LoglessPairHMM {
    pub fn initialize(&mut self, readMaxLength: i32, haplotypeMaxLength: i32) -> HtsResult<()> {
        self.memory.initialize(readMaxLength, haplotypeMaxLength)
    }
    pub fn doNotUseTristateCorrection(&mut self) {
        self.memory.doNotUseTristateCorrection();
    }

    /// Fresh calculation with hapStartIndex zero.
    pub fn subComputeReadLikelihoodGivenHaplotypeLog10(
        &mut self,
        haplotypeBases: &[u8],
        read: Read<'_>,
    ) -> HtsResult<Likelihood> {
        self.memory.validateInput(haplotypeBases.len(), read)?;
        self.score(haplotypeBases, read)
    }

    fn score(&mut self, haplotypeBases: &[u8], read: Read<'_>) -> HtsResult<Likelihood> {
        let m = &mut self.memory;
        m.prepareTransitions(read, true)?;
        let cols = haplotypeBases.len();
        let row = &mut m.row[..=cols];
        row.fill(State {
            deleted: INITIAL_CONDITION / cols as f64,
            ..State::default()
        });
        let divisor = if m.doNotUseTristateCorrection {
            1.0
        } else {
            TRISTATE_CORRECTION
        };
        for (i, &x) in read.bases.iter().enumerate() {
            let t = m.transition[i];
            let error = if cols == 0 {
                continue;
            } else {
                qualToErrorProb(read.quals[i])?
            };
            let priors = [error / divisor, 1.0 - error];
            let mut diag = std::mem::take(&mut row[0]);
            let mut left = State::default();
            for (slot, &y) in row[1..].iter_mut().zip(haplotypeBases) {
                let prior = priors[usize::from((x == y) | (x == b'N') | (y == b'N'))];
                let above = *slot;
                let matched = prior
                    * (diag.matched * t.matchToMatch
                        + diag.inserted * t.indelToMatch
                        + diag.deleted * t.indelToMatch);
                let inserted =
                    above.matched * t.matchToInsertion + above.inserted * t.insertionToInsertion;
                let deleted =
                    left.matched * t.matchToDeletion + left.deleted * t.deletionToDeletion;
                diag = above;
                left = State {
                    matched,
                    inserted,
                    deleted,
                };
                *slot = left;
            }
        }
        let mut finalSumProbabilities = 0.0;
        for cell in &row[1..] {
            finalSumProbabilities += cell.matched + cell.inserted;
        }
        Ok(Likelihood {
            finalSumProbabilities,
            log10Likelihood: log10(finalSumProbabilities) - self.initialConditionLog10,
        })
    }

    pub fn computeReadLikelihoodGivenHaplotypeLog10(
        &mut self,
        haplotypeBases: &[u8],
        read: Read<'_>,
        nextHaplotypeBases: Option<&[u8]>,
    ) -> HtsResult<f64> {
        self.memory.validateInput(haplotypeBases.len(), read)?;
        // The look-ahead's only observable effect in the uncached path is
        // findFirstPositionWhereHaplotypesDiffer rejecting two empty arrays.
        if haplotypeBases.is_empty() && nextHaplotypeBases.is_some_and(<[u8]>::is_empty) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Haplotype1 is bad []",
            ));
        }
        let value = self.score(haplotypeBases, read)?.log10Likelihood;
        checked(value, haplotypeBases, read, "LoglessPairHMM")
    }
}

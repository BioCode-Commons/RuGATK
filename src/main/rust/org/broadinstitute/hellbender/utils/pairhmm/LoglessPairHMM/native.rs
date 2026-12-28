//! Scalar LOGLESS_CACHING scores for the ordinary GATK PairHMM. The Java
//! dispatcher requests a fresh calculation for every pair. Within one
//! read its transition probabilities are independent of the haplotype.
#![allow(non_snake_case)]
pub use crate::n2_memory_pairhmm::{Likelihood, Read};
use crate::{
    failure::HtsResult,
    n2_memory_pairhmm::{checked, N2MemoryPairHMM, State},
    pairhmm_model_native::qualToErrorProb,
    pairhmm_native::Prefix,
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
        self.score(haplotypeBases, read, true, Prefix::default())
    }

    fn score(
        &mut self,
        haplotypeBases: &[u8],
        read: Read<'_>,
        recacheReadValues: bool,
        prefix: Prefix<'_>,
    ) -> HtsResult<Likelihood> {
        let m = &mut self.memory;
        m.prepareTransitions(read, recacheReadValues)?;
        let cols = haplotypeBases.len();
        let row = &mut m.row[..=cols];
        let top = State {
            deleted: INITIAL_CONDITION / cols as f64,
            ..State::default()
        };
        let start = prefix.hapStartIndex;
        let next = prefix.nextHapStartIndex;
        // The preceding allele already left the final row through start.
        // Initialize only the suffix. Its top-left predecessor is independent
        // of the column because the full haplotype length has not changed.
        row[start + 1..].fill(top);
        let mut aboveLeft = top;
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
            let mut diag = aboveLeft;
            let mut left = if start == 0 {
                State::default()
            } else {
                prefix.column[i]
            };
            aboveLeft = left;
            for (slot, &y) in row[start + 1..].iter_mut().zip(&haplotypeBases[start..]) {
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
            if next > start {
                prefix.column[i] = row[next];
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
        self.computeForAllele(
            haplotypeBases,
            read,
            nextHaplotypeBases,
            true,
            Prefix::default(),
        )
    }

    // The matrix dispatcher visits all alleles of one immutable read in
    // order. Refresh on its first allele and on every public single-pair call.
    pub(crate) fn computeForAllele(
        &mut self,
        haplotypeBases: &[u8],
        read: Read<'_>,
        nextHaplotypeBases: Option<&[u8]>,
        recacheReadValues: bool,
        prefix: Prefix<'_>,
    ) -> HtsResult<f64> {
        self.memory.validateInput(haplotypeBases.len(), read)?;
        // Preserve the look-ahead exception before computing any probabilities.
        if haplotypeBases.is_empty() && nextHaplotypeBases.is_some_and(<[u8]>::is_empty) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Haplotype1 is bad []",
            ));
        }
        let value = self
            .score(haplotypeBases, read, recacheReadValues, prefix)?
            .log10Likelihood;
        checked(value, haplotypeBases, read, "LoglessPairHMM")
    }
}

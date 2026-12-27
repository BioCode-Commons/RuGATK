//! GATK's Java LOGLESS_CACHING PDPairHMM. AVX_LOGLESS_CACHING uses
//! different arithmetic and is deliberately outside this implementation.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    n2_memory_pairhmm::{checked, State},
    n2_memory_pd_pairhmm::N2MemoryPDPairHMM,
    pairhmm_model_native::qualToErrorProb,
    partially_determined_haplotype::PartiallyDeterminedHaplotype as PD,
    qual_quantizer::log10,
    queryname_sam::exception,
};
use rupicard_jdk::java::lang::math::max_f64;

pub use crate::n2_memory_pairhmm::{Likelihood, Read};
const INITIAL_CONDITION: f64 = f64::from_bits(2043u64 << 52); // 2^1020
const TRISTATE_CORRECTION: f64 = 3.0;

fn maximum(a: State, b: State) -> State {
    State {
        matched: max_f64(a.matched, b.matched),
        inserted: max_f64(a.inserted, b.inserted),
        deleted: max_f64(a.deleted, b.deleted),
    }
}

// SNP allele bits are interpreted only when the SNP flag is set. The
// deletion flags stay in their original positions. The private top bit
// allows an N in the read to match every column, including non-ACGT bases.
const WILDCARD: u8 = 0x80;
const CANONICAL: u8 = PD::A | PD::C | PD::G | PD::T;
const DELETION: u8 = PD::DEL_START | PD::DEL_END;

fn canonical(x: u8) -> u8 {
    match x {
        b'A' => PD::A,
        b'C' => PD::C,
        b'G' => PD::G,
        b'T' => PD::T,
        b'N' => WILDCARD,
        _ => 0,
    }
}

fn matchingBases(y: u8, pd: u8) -> u8 {
    let exact = if y == b'N' { CANONICAL } else { canonical(y) };
    let snps = if pd & PD::SNP != 0 { pd & CANONICAL } else { 0 };
    WILDCARD | exact | snps | (pd & DELETION)
}

pub fn isBasePDMatching(x: u8, hapPDBases: u8) -> HtsResult<bool> {
    if hapPDBases & PD::SNP == 0 {
        return Ok(false);
    }
    let mask = match x {
        b'A' | b'a' => PD::A,
        b'C' | b'c' => PD::C,
        b'T' | b't' => PD::T,
        b'G' | b'g' => PD::G,
        _ => {
            return Err(exception(
                "java.lang.RuntimeException",
                "Found unexpected base in alt alleles",
            ))
        }
    };
    Ok(hapPDBases & mask != 0)
}

pub struct LoglessPDPairHMM {
    memory: N2MemoryPDPairHMM,
    initialConditionLog10: f64,
}

impl Default for LoglessPDPairHMM {
    fn default() -> Self {
        Self {
            memory: N2MemoryPDPairHMM::default(),
            initialConditionLog10: log10(INITIAL_CONDITION),
        }
    }
}

impl LoglessPDPairHMM {
    pub fn doNotUseTristateCorrection(&mut self) {
        self.memory.doNotUseTristateCorrection();
    }
    pub fn initialize(&mut self, readMaxLength: i32, haplotypeMaxLength: i32) -> HtsResult<()> {
        self.memory.initialize(readMaxLength, haplotypeMaxLength)
    }

    /// The Java caller disables prefix caching and passes hapStartIndex=0.
    /// Compute the raw final sum as well as the likelihood, without reassociation.
    pub fn subComputeReadLikelihoodGivenHaplotypeLog10(
        &mut self,
        haplotypeBases: &[u8],
        haplotypePDBases: &[u8],
        read: Read<'_>,
        recacheReadValues: bool,
    ) -> HtsResult<Likelihood> {
        let m = &mut self.memory.matrix;
        let cols = haplotypeBases.len();
        let n = read.bases.len();
        m.validateInput(cols, read)?;
        m.prepareTransitions(read, recacheReadValues)?;
        if n != 0 && haplotypePDBases.len() < cols {
            let j = haplotypePDBases.len();
            return Err(exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {j} out of bounds for length {j}"),
            ));
        }

        let initial = State {
            deleted: INITIAL_CONDITION / cols as f64,
            ..State::default()
        };
        let row = &mut m.row[..=cols];
        row.fill(initial);
        self.memory.columnMasks.clear();
        self.memory.columnMasks.extend(
            haplotypeBases
                .iter()
                .zip(haplotypePDBases)
                .map(|(&y, &pd)| matchingBases(y, pd)),
        );
        let divisor = if m.doNotUseTristateCorrection {
            1.0
        } else {
            TRISTATE_CORRECTION
        };
        // The Java state persists across read rows. An open deletion carries
        // its flag but not a probability into the new row (column 0 is zero).
        let mut insideDel = false;
        let mut sum = 0.0;
        for i in 0..n {
            let t = m.transition[i];
            let x = read.bases[i];
            let error = qualToErrorProb(read.quals[i])?;
            let priors = [error / divisor, 1.0 - error];
            let key = canonical(x);
            let (mask, columns) = if key != 0 {
                (key, &self.memory.columnMasks)
            } else {
                // For a lower-case or ambiguous read base, preserve case-sensitive
                // equality and Java's short circuit before checking a SNP mask.
                self.memory.exceptionalMasks.clear();
                for (&y, &pd) in haplotypeBases.iter().zip(haplotypePDBases) {
                    let same = x == y || y == b'N' || isBasePDMatching(x, pd)?;
                    self.memory
                        .exceptionalMasks
                        .push((pd & DELETION) | u8::from(same));
                }
                (1, &self.memory.exceptionalMasks)
            };
            let mut diag = std::mem::take(&mut row[0]);
            let mut left = State::default();
            let mut branch = State::default();
            for (slot, &pd) in row[1..].iter_mut().zip(columns) {
                let prior = priors[usize::from(pd & mask != 0)];
                let above = *slot;
                let matched = prior
                    * (diag.matched * t.matchToMatch
                        + diag.inserted * t.indelToMatch
                        + diag.deleted * t.indelToMatch);
                let deleted =
                    left.matched * t.matchToDeletion + left.deleted * t.deletionToDeletion;
                let inserted =
                    above.matched * t.matchToInsertion + above.inserted * t.insertionToInsertion;
                // The terminal sum uses the unmerged state, including at a
                // deletion end. Keep Java's grouping and left-to-right order.
                if i + 1 == n {
                    sum += matched + inserted;
                }
                let mut value = State {
                    matched,
                    inserted,
                    deleted,
                };
                // All subsequent consumers of a DEL_END cell take exactly
                // the element-wise maximum, whether below it, right of it,
                // or diagonally adjacent. Fold the two states here once.
                if pd & (PD::DEL_START | PD::DEL_END) != 0 {
                    if !insideDel {
                        branch = left;
                    }
                    if pd & PD::DEL_END != 0 {
                        value = maximum(branch, value);
                        insideDel = false;
                    } else {
                        insideDel = true;
                    }
                }
                diag = above;
                *slot = value;
                left = value;
            }
        }
        Ok(Likelihood {
            finalSumProbabilities: sum,
            log10Likelihood: log10(sum) - self.initialConditionLog10,
        })
    }

    pub fn computeReadLikelihoodGivenHaplotypeLog10(
        &mut self,
        haplotypeBases: &[u8],
        haplotypePDBases: &[u8],
        read: Read<'_>,
        recacheReadValues: bool,
    ) -> HtsResult<f64> {
        let value = self
            .subComputeReadLikelihoodGivenHaplotypeLog10(
                haplotypeBases,
                haplotypePDBases,
                read,
                recacheReadValues,
            )?
            .log10Likelihood;
        checked(value, haplotypeBases, read, "LoglessPDPairHMM")
    }
}

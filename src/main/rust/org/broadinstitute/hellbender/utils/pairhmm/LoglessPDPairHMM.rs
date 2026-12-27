//! LOGLESS_CACHING and the common rolling DP for the three native PD arithmetic orders.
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

pub(crate) fn matchingBases(y: u8, pd: u8) -> u8 {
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

#[cfg(target_arch = "x86_64")]
#[path = "LoglessPDPairHMM/avx2.rs"]
mod avx2;
#[cfg(target_arch = "x86_64")]
#[path = "LoglessPDPairHMM/avx512.rs"]
mod avx512;

pub struct LoglessPDPairHMM {
    #[cfg(target_arch = "x86_64")]
    stripe: avx512::Scratch,
    #[cfg(target_arch = "x86_64")]
    stripe4: avx2::Scratch,
    memory: N2MemoryPDPairHMM,
    initialConditionLog10: f64,
}

impl Default for LoglessPDPairHMM {
    fn default() -> Self {
        Self {
            #[cfg(target_arch = "x86_64")]
            stripe: avx512::Scratch::default(),
            #[cfg(target_arch = "x86_64")]
            stripe4: avx2::Scratch::default(),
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
        self.computeOrdered::<0>(
            haplotypeBases,
            haplotypePDBases,
            read,
            recacheReadValues,
            None,
        )
    }

    /// WIDTH=0 preserves Java. 1 is the GKL serial order, also used
    /// for incomplete batches. 4 and 8 are its AVX2 and AVX512 orders.
    #[inline(always)]
    pub(crate) fn computeOrdered<const WIDTH: usize>(
        &mut self,
        haplotypeBases: &[u8],
        haplotypePDBases: &[u8],
        read: Read<'_>,
        recacheReadValues: bool,
        columnMasks: Option<&[u8]>,
    ) -> HtsResult<Likelihood> {
        use crate::vector_logless_pair_pdhmm::PROBABILITIES;
        let m = &mut self.memory.matrix;
        let cols = haplotypeBases.len();
        let n = read.bases.len();
        m.validateInput(cols, read)?;
        let mut errorProbabilities = None;
        if WIDTH == 0 {
            m.prepareTransitions(read, recacheReadValues)?;
        } else {
            let p = &*PROBABILITIES;
            errorProbabilities = Some(&p.errors);
            if recacheReadValues {
                p.initializeProbabilities(read, &mut m.transition[..n])?;
            }
        }
        if n != 0 && haplotypePDBases.len() < cols {
            let j = haplotypePDBases.len();
            return Err(exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {j} out of bounds for length {j}"),
            ));
        }

        #[cfg(target_arch = "x86_64")]
        if WIDTH == 8 && std::is_x86_feature_detected!("avx512f") {
            if let (Some(masks), Some(errors)) = (columnMasks, errorProbabilities) {
                // SAFETY: all validation and probability initialization
                // above precede this CPU-specific kernel. AVX512F is checked.
                let value = unsafe { self.stripe.compute(masks, read, &m.transition[..n], errors) };
                if let Some(sum) = value {
                    return Ok(Likelihood {
                        finalSumProbabilities: sum,
                        log10Likelihood: sum.log10() - INITIAL_CONDITION.log10(),
                    });
                }
            }
        }
        #[cfg(target_arch = "x86_64")]
        if WIDTH == 4 && std::is_x86_feature_detected!("avx2") {
            if let (Some(masks), Some(errors)) = (columnMasks, errorProbabilities) {
                // SAFETY: all validation and probability initialization
                // above precede this CPU-specific kernel. AVX2 is checked.
                let value = unsafe {
                    self.stripe4
                        .compute(masks, read, &m.transition[..n], errors)
                };
                if let Some(sum) = value {
                    return Ok(Likelihood {
                        finalSumProbabilities: sum,
                        log10Likelihood: sum.log10() - INITIAL_CONDITION.log10(),
                    });
                }
            }
        }
        let initial = State {
            deleted: INITIAL_CONDITION / cols as f64,
            ..State::default()
        };
        let row = &mut m.row[..=cols];
        row.fill(initial);
        // A native batch can share the haplotype masks between all
        // workers. A one-pair Java call uses its local reusable buffer.
        let prepared = if let Some(masks) = columnMasks {
            masks
        } else {
            self.memory.columnMasks.clear();
            self.memory.columnMasks.extend(
                haplotypeBases
                    .iter()
                    .zip(haplotypePDBases)
                    .map(|(&y, &pd)| matchingBases(y, pd)),
            );
            self.memory.columnMasks.as_slice()
        };
        let divisor = if WIDTH == 0 && m.doNotUseTristateCorrection {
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
            if WIDTH > 1 {
                insideDel = false;
            }
            let error = match errorProbabilities {
                None => qualToErrorProb(read.quals[i])?,
                Some(errors) => errors[read.quals[i] as usize],
            };
            let priors = [error / divisor, 1.0 - error];
            let key = canonical(x);
            let (mask, columns) = if key != 0 {
                (key, prepared)
            } else {
                // For a lower-case or ambiguous read base, preserve case-sensitive
                // equality and Java's short circuit before checking a SNP mask.
                self.memory.exceptionalMasks.clear();
                for (&y, &pd) in haplotypeBases.iter().zip(haplotypePDBases) {
                    let same = x == y
                        || y == b'N'
                        || if WIDTH > 1 {
                            // GKL converts lower-case letters for the SNP mask only.
                            let prime = match x.to_ascii_uppercase() {
                                b'C' => PD::C,
                                b'G' => PD::G,
                                b'T' => PD::T,
                                _ => PD::A,
                            };
                            pd & PD::SNP != 0 && pd & prime != 0
                        } else {
                            isBasePDMatching(x, pd)?
                        };
                    self.memory
                        .exceptionalMasks
                        .push((pd & DELETION) | u8::from(same));
                }
                (1, self.memory.exceptionalMasks.as_slice())
            };
            let mut diag = std::mem::take(&mut row[0]);
            let mut left = State::default();
            let mut branch = State::default();
            for (slot, &pd) in row[1..].iter_mut().zip(columns) {
                let prior = priors[usize::from(pd & mask != 0)];
                let above = *slot;
                // The x86-64 GKL 0.9.1 AVX512 kernel rounds the first product
                // of each inner sum and fuses the second. AVX2 does not contract.
                let scale = if WIDTH == 8 {
                    let indels = diag
                        .deleted
                        .mul_add(t.indelToMatch, diag.inserted * t.indelToMatch);
                    diag.matched.mul_add(t.matchToMatch, indels)
                } else if WIDTH == 4 {
                    diag.matched * t.matchToMatch
                        + (diag.inserted * t.indelToMatch + diag.deleted * t.indelToMatch)
                } else {
                    diag.matched * t.matchToMatch
                        + diag.inserted * t.indelToMatch
                        + diag.deleted * t.indelToMatch
                };
                let matched = prior * scale;
                let (deleted, inserted) = if WIDTH == 8 {
                    (
                        left.deleted
                            .mul_add(t.deletionToDeletion, left.matched * t.matchToDeletion),
                        above
                            .inserted
                            .mul_add(t.insertionToInsertion, above.matched * t.matchToInsertion),
                    )
                } else {
                    (
                        left.matched * t.matchToDeletion + left.deleted * t.deletionToDeletion,
                        above.matched * t.matchToInsertion
                            + above.inserted * t.insertionToInsertion,
                    )
                };
                // The terminal sum uses the unmerged state, including at a
                // deletion end. Keep Java's grouping and left-to-right order.
                if WIDTH != 8 && i + 1 == n {
                    sum += matched + inserted;
                }
                let mut value = State {
                    matched,
                    inserted,
                    deleted,
                };
                if WIDTH == 8 {
                    *slot = value;
                }
                // All subsequent consumers of a DEL_END cell take exactly
                // the element-wise maximum, whether below it, right of it,
                // or diagonally adjacent. Fold the two states here once.
                if pd & (PD::DEL_START | PD::DEL_END) != 0 {
                    if !insideDel {
                        branch = left;
                    }
                    if pd & PD::DEL_END != 0 {
                        value = maximum(branch, value);
                        if WIDTH == 8 && i + 1 < n {
                            *slot = value;
                        }
                        insideDel = false;
                    } else {
                        insideDel = true;
                    }
                }
                diag = above;
                if WIDTH != 8 {
                    *slot = value;
                }
                left = value;
            }
        }
        // In the fused loop only a DEL_END needs the final-row test.
        // Retain the unmerged last row for the exact terminal reduction.
        if WIDTH == 8 {
            for cell in &row[1..] {
                sum += cell.matched + cell.inserted;
            }
        }
        Ok(Likelihood {
            finalSumProbabilities: sum,
            log10Likelihood: if WIDTH == 0 {
                log10(sum) - self.initialConditionLog10
            } else {
                sum.log10() - INITIAL_CONDITION.log10()
            },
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

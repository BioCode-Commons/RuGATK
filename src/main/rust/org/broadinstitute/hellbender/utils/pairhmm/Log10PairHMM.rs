//! Log10PairHMM.java for the EXACT and ORIGINAL scalar implementations.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    math_utils_native::{approximateLog10SumLog10, Log10Math},
    n2_memory_pairhmm::{checked, N2MemoryPairHMM, Read, State},
    pairhmm_model_native::{qualToProbLog10, qualToTransProbsLog10},
    pairhmm_native::{computeMatrix, length},
    qual_quantizer::log10,
    quality_utils::qual_to_error_prob_log10,
    queryname_sam::exception,
};

const IMPOSSIBLE: State = State {
    matched: f64::NEG_INFINITY,
    inserted: f64::NEG_INFINITY,
    deleted: f64::NEG_INFINITY,
};

pub struct Log10PairHMM {
    memory: N2MemoryPairHMM,
    doExactLog10: bool,
    mLogLikelihoodArray: Option<Vec<f64>>,
    math: Log10Math,
}

impl Log10PairHMM {
    pub fn new(doExactLog10: bool) -> Self {
        Self {
            memory: Default::default(),
            doExactLog10,
            mLogLikelihoodArray: None,
            math: crate::genotype_gvcfs_native::genotypingMath(),
        }
    }
    pub fn isDoingExactLog10Calculations(&self) -> bool {
        self.doExactLog10
    }
    pub fn initialize(&mut self, readMaxLength: i32, haplotypeMaxLength: i32) -> HtsResult<()> {
        self.memory.initialize(readMaxLength, haplotypeMaxLength)
    }
    pub fn doNotUseTristateCorrection(&mut self) {
        self.memory.doNotUseTristateCorrection();
    }
    pub fn getLogLikelihoodArray(&self) -> Option<&[f64]> {
        self.mLogLikelihoodArray.as_deref()
    }

    fn initializeLog10Probabilities(m: &mut N2MemoryPairHMM, read: Read<'_>) -> HtsResult<()> {
        for (i, t) in m.transition[..read.bases.len()].iter_mut().enumerate() {
            *t = qualToTransProbsLog10(
                read.insertionGOP[i],
                read.deletionGOP[i],
                read.overallGCP[i],
            )?;
        }
        Ok(())
    }

    // MathUtils.approximateLog10SumLog10(double[]) selects the first
    // maximum, then visits the remaining terms in input order. This is
    // observably different from the scalar three-argument overload.
    #[inline]
    fn myLog10SumLog10<const EXACT: bool, const N: usize>(
        math: &Log10Math,
        v: [f64; N],
    ) -> HtsResult<f64> {
        let mut first = 0;
        for i in 1..N {
            if v[i] > v[first] {
                first = i
            }
        }
        if EXACT {
            // Keep the double[] overload's exact order. Specializing it for
            // a 2/3-way cell avoids repeated max scans and indirect math calls.
            use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
            let max = v[first];
            if max == f64::NEG_INFINITY {
                return Ok(max);
            }
            let mut weight = 1.0;
            for (i, &x) in v.iter().enumerate() {
                if i != first {
                    let delta = x - max;
                    // The running sum starts at 1, so 10^-16 is already below half an ULP.
                    if delta <= -16.0 {
                        continue;
                    }
                    weight += probability_pow10(delta);
                }
            }
            if !weight.is_finite() {
                return math.log10SumLog10(&v);
            }
            return Ok(max + if weight == 1.0 { 0.0 } else { log10(weight) });
        }
        let mut sum = v[first];
        for (i, &x) in v.iter().enumerate() {
            if i != first && x != f64::NEG_INFINITY {
                sum = approximateLog10SumLog10(sum, x);
            }
        }
        Ok(sum)
    }

    fn subComputeReadLikelihoodGivenHaplotypeLog10<const EXACT: bool>(
        m: &mut N2MemoryPairHMM,
        math: &Log10Math,
        haplotype: &[u8],
        read: Read<'_>,
        hapStartIndex: usize,
        nextHapStartIndex: usize,
        prefix: &mut [State],
    ) -> HtsResult<f64> {
        if haplotype.is_empty() {
            return Err(exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index 1 out of bounds for length 1",
            ));
        }
        let row = &mut m.row[..=haplotype.len()];
        // Priors and transitions depend only on this read, the current
        // symbols and haplotype length. For two equally long haplotypes we
        // can keep the prefix of the final row and one column for each read
        // position. Never carry cells across reads or a length change.
        let top = State {
            deleted: log10(1.0 / haplotype.len() as f64),
            ..IMPOSSIBLE
        };
        row[hapStartIndex + 1..].fill(top);
        let mut above_left = top;
        let correction = if m.doNotUseTristateCorrection {
            0.0
        } else {
            log10(3.0)
        };
        for (i, &x) in read.bases.iter().enumerate() {
            let t = m.transition[i];
            let mismatch = qual_to_error_prob_log10(read.quals[i]) - correction;
            let matched = if read.quals[i] == 255 {
                None
            } else {
                Some(qualToProbLog10(read.quals[i])?)
            };
            let mut diagonal = above_left;
            let mut left = if hapStartIndex == 0 {
                IMPOSSIBLE
            } else {
                prefix[i]
            };
            above_left = left;
            for (slot, &y) in row[hapStartIndex + 1..]
                .iter_mut()
                .zip(&haplotype[hapStartIndex..])
            {
                let prior = if x == y || x == b'N' || y == b'N' {
                    match matched {
                        Some(v) => v,
                        None => qualToProbLog10(read.quals[i])?,
                    }
                } else {
                    mismatch
                };
                let above = *slot;
                left = State {
                    matched: prior
                        + Self::myLog10SumLog10::<EXACT, 3>(
                            math,
                            [
                                diagonal.matched + t.matchToMatch,
                                diagonal.inserted + t.indelToMatch,
                                diagonal.deleted + t.indelToMatch,
                            ],
                        )?,
                    inserted: Self::myLog10SumLog10::<EXACT, 2>(
                        math,
                        [
                            above.matched + t.matchToInsertion,
                            above.inserted + t.insertionToInsertion,
                        ],
                    )?,
                    deleted: Self::myLog10SumLog10::<EXACT, 2>(
                        math,
                        [
                            left.matched + t.matchToDeletion,
                            left.deleted + t.deletionToDeletion,
                        ],
                    )?,
                };
                *slot = left;
                diagonal = above;
            }
            if nextHapStartIndex > hapStartIndex {
                prefix[i] = row[nextHapStartIndex];
            }
        }
        let mut result =
            Self::myLog10SumLog10::<EXACT, 2>(math, [row[1].matched, row[1].inserted])?;
        for s in &row[2..] {
            result = Self::myLog10SumLog10::<EXACT, 3>(math, [result, s.matched, s.inserted])?;
        }
        checked(result, haplotype, read, "Log10PairHMM")
    }

    pub fn computeLog10Likelihoods(
        &mut self,
        alleles: &[&[u8]],
        reads: &[Read<'_>],
    ) -> HtsResult<Vec<Vec<f64>>> {
        if reads.is_empty() {
            return Ok(vec![Vec::new(); alleles.len()]);
        }
        self.initialize(
            length(reads.iter().map(|r| r.bases.len()).max().unwrap_or(0))?,
            length(alleles.iter().map(|h| h.len()).max().unwrap_or(0))?,
        )?;
        let m = &mut self.memory;
        let mut boundaries = Vec::with_capacity(alleles.len() + 1);
        boundaries.push(0);
        for pair in alleles.windows(2) {
            let (one, two) = (pair[0], pair[1]);
            let shared = if one.len() == two.len() {
                one.iter().zip(two).take_while(|(x, y)| x == y).count()
            } else {
                0
            };
            // As in PairHMM, a retreat would require columns that were
            // not saved. Recalculate from zero on the next haplotype.
            boundaries.push(if shared < *boundaries.last().unwrap() {
                0
            } else {
                shared
            });
        }
        boundaries.push(0);
        let mut prefix = vec![
            IMPOSSIBLE;
            if boundaries.iter().any(|&i| i > 0) {
                reads.iter().map(|r| r.bases.len()).max().unwrap_or(0)
            } else {
                0
            }
        ];
        computeMatrix(
            &mut self.mLogLikelihoodArray,
            alleles.len(),
            reads.len(),
            |a, r| {
                let (bases, read) = (alleles[a], reads[r]);
                m.validateInput(bases.len(), read)?;
                if bases.is_empty() && alleles.get(a + 1).is_some_and(|h| h.is_empty()) {
                    return Err(exception(
                        "java.lang.IllegalArgumentException",
                        "Haplotype1 is bad []",
                    ));
                }
                // One transition row set per read, shared by all its haplotypes.
                if a == 0 {
                    Self::initializeLog10Probabilities(m, read)?;
                }
                if self.doExactLog10 {
                    Self::subComputeReadLikelihoodGivenHaplotypeLog10::<true>(
                        m,
                        &self.math,
                        bases,
                        read,
                        boundaries[a],
                        boundaries[a + 1],
                        &mut prefix,
                    )
                } else {
                    Self::subComputeReadLikelihoodGivenHaplotypeLog10::<false>(
                        m,
                        &self.math,
                        bases,
                        read,
                        boundaries[a],
                        boundaries[a + 1],
                        &mut prefix,
                    )
                }
            },
        )
    }
}

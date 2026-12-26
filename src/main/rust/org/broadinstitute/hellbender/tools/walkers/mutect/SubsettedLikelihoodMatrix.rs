//! Read-only row projection without copying the underlying likelihoods.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, likelihood_matrix::LikelihoodMatrix, queryname_sam::exception};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

pub struct SubsettedLikelihoodMatrix<'a, E> {
    matrix: LikelihoodMatrix<'a>,
    evidence: &'a [E],
    alleles: Vec<Allele>,
    newToOldIndexMap: Vec<usize>,
}
fn checked<T>(values: &[T], index: i32) -> HtsResult<&T> {
    values.get(index as usize).ok_or_else(|| {
        exception(
            "java.lang.IndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {}", values.len()),
        )
    })
}

impl<'a, E> SubsettedLikelihoodMatrix<'a, E> {
    /// LikelihoodMatrix stores numeric rows; its identity lists are provided
    /// separately and stay in the source matrix's order.
    pub fn new(
        matrix: LikelihoodMatrix<'a>,
        originalAlleles: &[Allele],
        evidence: &'a [E],
        alleles: Vec<Allele>,
    ) -> HtsResult<Self> {
        if originalAlleles.len() != matrix.numberOfAlleles() as usize
            || evidence.len() != matrix.evidenceCount() as usize
        {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Allele and evidence counts must match the source matrix",
            ));
        }
        let newToOldIndexMap = alleles
            .iter()
            .map(|a| {
                originalAlleles.iter().position(|b| a == b).ok_or_else(|| {
                    exception(
                        "java.lang.IllegalArgumentException",
                        "All alleles must be found in likelihoods matrix",
                    )
                })
            })
            .collect::<HtsResult<_>>()?;
        Ok(Self {
            matrix,
            evidence,
            alleles,
            newToOldIndexMap,
        })
    }
    pub fn excludingAllele(
        matrix: LikelihoodMatrix<'a>,
        originalAlleles: &[Allele],
        evidence: &'a [E],
        excludedAllele: &Allele,
    ) -> HtsResult<Self> {
        let alleles: Vec<_> = originalAlleles
            .iter()
            .filter(|a| !Self::basesMatch(a, excludedAllele))
            .cloned()
            .collect();
        if alleles.len() + 1 != matrix.numberOfAlleles() as usize {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "More than one allele excluded.",
            ));
        }
        Self::new(matrix, originalAlleles, evidence, alleles)
    }
    pub fn basesMatch(a: &Allele, b: &Allele) -> bool {
        // Java compares getBases(), including the shared empty sequence for
        // symbolic alleles. Display bytes and reference flags are ignored.
        a.getBases() == b.getBases()
    }
    pub fn evidence(&self) -> &'a [E] {
        self.evidence
    }
    pub fn alleles(&self) -> &[Allele] {
        &self.alleles
    }
    pub fn set(&self, _alleleIndex: i32, _evidenceIndex: i32, _value: f64) -> HtsResult<()> {
        Err(exception(
            "java.lang.UnsupportedOperationException",
            "Subsetted likelihood matrices are immutable.",
        ))
    }
    pub fn get(&self, alleleIndex: i32, evidenceIndex: i32) -> HtsResult<f64> {
        // Int2IntArrayMap returns its default value (zero) on a missing key.
        let old = self
            .newToOldIndexMap
            .get(alleleIndex as usize)
            .copied()
            .unwrap_or(0);
        let row = checked(self.matrix.rows(), old as i32)?;
        checked(*row, evidenceIndex).copied()
    }
    pub fn indexOfAllele(&self, allele: &Allele) -> i32 {
        self.alleles
            .iter()
            .position(|a| a == allele)
            .map_or(-1, |i| i as i32)
    }
    pub fn indexOfEvidence(&self, evidence: &E) -> i32
    where
        E: PartialEq,
    {
        self.evidence
            .iter()
            .position(|e| e == evidence)
            .map_or(-1, |i| i as i32)
    }
    pub fn numberOfAlleles(&self) -> i32 {
        self.alleles.len() as i32
    }
    pub fn evidenceCount(&self) -> i32 {
        self.matrix.evidenceCount()
    }
    pub fn getAllele(&self, alleleIndex: i32) -> HtsResult<&Allele> {
        checked(&self.alleles, alleleIndex)
    }
    pub fn getEvidence(&self, evidenceIndex: i32) -> HtsResult<&'a E> {
        checked(self.evidence, evidenceIndex)
    }
    pub fn copyAlleleLikelihoods(
        &self,
        _alleleIndex: i32,
        _dest: &mut [f64],
        _offset: i32,
    ) -> HtsResult<()> {
        Err(exception(
            "java.lang.UnsupportedOperationException",
            "Subsetted likelihood matrices are not meant to be copied.",
        ))
    }
}

impl<'a, E> SubsettedLikelihoodMatrix<'a, E> {
    /// A row projection for read-only RealMatrix consumers. The underlying
    /// likelihood values stay in their original storage.
    pub(crate) fn borrowedRows(&self) -> Vec<&'a [f64]> {
        let source = self.matrix.rows();
        self.newToOldIndexMap.iter().map(|&i| source[i]).collect()
    }
}

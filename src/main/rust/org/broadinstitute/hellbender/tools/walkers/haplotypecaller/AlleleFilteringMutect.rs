//! Mutect's genotype evidence for a candidate allele and its inverse.
//! Rows follow AlleleLikelihoods.sampleMatrix, including cases where the
//! inverse/reference row is second. The read likelihoods are not rescaled.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, likelihood_matrix::LikelihoodMatrix, queryname_sam::exception,
    somatic_genotyping_engine::SomaticGenotypingEngine, somatic_likelihoods_engine::logEvidence,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

/// InverseAllele has a distinct Java class and prefixes getBases with '~'.
/// Do not reinterpret it as an ordinary allele with the same reference flag.
#[derive(Clone, Copy)]
pub enum FilteringAllele<'a> {
    Direct(&'a Allele),
    Inverse {
        original: &'a Allele,
        isReference: bool,
    },
}
impl FilteringAllele<'_> {
    fn isReference(&self) -> bool {
        match self {
            Self::Direct(a) => a.isReference(),
            Self::Inverse { isReference, .. } => *isReference,
        }
    }
}

pub struct AlleleFilteringMutect<'a> {
    pub genotypingEngine: &'a SomaticGenotypingEngine,
}

#[derive(Clone, Copy, Debug)]
pub struct AlleleEvidence {
    pub logEvidenceWithoutThisAllele: f64,
    pub logEvidenceWithAllAlleles: f64,
}
impl AlleleEvidence {
    pub fn somaticAltLogOdds(self) -> f64 {
        -self.logEvidenceWithAllAlleles + self.logEvidenceWithoutThisAllele
    }
}

impl<'a> AlleleFilteringMutect<'a> {
    pub fn new(genotypingEngine: &'a SomaticGenotypingEngine) -> Self {
        Self { genotypingEngine }
    }

    pub fn getAlleleLikelihoodVsInverse(
        &self,
        matrices: &[LikelihoodMatrix<'_>],
        alleles: &[FilteringAllele<'_>],
    ) -> HtsResult<i32> {
        let alleleLogOdds = self.evidence(matrices, alleles)?.somaticAltLogOdds();
        Ok((10.0 * alleleLogOdds) as i32)
    }

    /// CombinedLikelihoodMatrix concatenates the samples in input order.
    /// A single sample already has the correct ordering and can be borrowed.
    pub fn evidence(
        &self,
        matrices: &[LikelihoodMatrix<'_>],
        alleles: &[FilteringAllele<'_>],
    ) -> HtsResult<AlleleEvidence> {
        let first = matrices.first().ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        let n = alleles.len();
        if matrices.iter().any(|m| m.rows().len() != n) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Allele count must match the source matrix",
            ));
        }
        if matrices.len() == 1 {
            return self.evaluate(*first, alleles);
        }
        let size = matrices
            .iter()
            .try_fold(0i32, |sum, m| sum.checked_add(m.evidenceCount()))
            .ok_or_else(|| {
                exception(
                    "java.lang.OutOfMemoryError",
                    "Required array length too large",
                )
            })?;
        let combined: Vec<Vec<f64>> = (0..n)
            .map(|i| {
                let mut row = Vec::with_capacity(size as usize);
                for matrix in matrices {
                    row.extend_from_slice(matrix.rows()[i]);
                }
                row
            })
            .collect();
        let rows: Vec<_> = combined.iter().map(Vec::as_slice).collect();
        self.evaluate(
            LikelihoodMatrix::new(&rows, size).map_err(internal)?,
            alleles,
        )
    }
    fn evaluate(
        &self,
        matrix: LikelihoodMatrix<'_>,
        alleles: &[FilteringAllele<'_>],
    ) -> HtsResult<AlleleEvidence> {
        let reference = alleles
            .iter()
            .position(FilteringAllele::isReference)
            .map_or(-1, |n| n as i32);
        let index = 1 - reference;
        let remove = alleles.get(index as usize).ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                format!("Index {index} out of bounds for length {}", alleles.len()),
            )
        })?;
        let FilteringAllele::Direct(excluded) = remove else {
            return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException","Inverse allele removed in filtering"));
        };
        // SubsettedLikelihoodMatrix.excludingAllele compares bases, ignoring
        // reference flags. Inverse alleles have a leading '~' and cannot match
        // a direct allele. A subset can borrow all remaining rows.
        let kept: Vec<_> = alleles
            .iter()
            .zip(matrix.rows())
            .filter_map(|(a, &row)| match a {
                FilteringAllele::Direct(real) if real.getBases() == excluded.getBases() => None,
                _ => Some(row),
            })
            .collect();
        if kept.len() + 1 != alleles.len() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "More than one allele excluded.",
            ));
        }
        let evidence = |m: LikelihoodMatrix<'_>| {
            if m.evidenceCount() == 0 {
                Ok(0.0)
            } else {
                logEvidence(
                    m,
                    &self.genotypingEngine.makePriorPseudocounts(m.rows().len()),
                )
            }
        };
        let without = LikelihoodMatrix::new(&kept, matrix.evidenceCount()).map_err(internal)?;
        Ok(AlleleEvidence {
            logEvidenceWithoutThisAllele: evidence(without)?,
            logEvidenceWithAllAlleles: evidence(matrix)?,
        })
    }
}

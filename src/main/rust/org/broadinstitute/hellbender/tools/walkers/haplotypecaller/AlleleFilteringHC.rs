//! Per-allele HaplotypeCaller evidence from the inverse and direct likelihood rows.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    genotype_likelihood_calculator::log10GenotypeLikelihoods,
    genotyping_data::sampleError,
    inverse_allele::InverseAllele,
    likelihood_matrix::LikelihoodMatrix,
    ploidy_model::PloidyModel,
    queryname_sam::exception,
};

/// The original genotyping engine supplies the sample ploidies. Its allele
/// frequency calculator is not consulted by getAlleleLikelihoodVsInverse.
pub struct AlleleFilteringHC<'a> {
    ploidy: &'a dyn PloidyModel,
}

impl<'a> AlleleFilteringHC<'a> {
    pub fn new(ploidy: &'a dyn PloidyModel) -> Self { Self { ploidy } }

    pub fn getAlleleLikelihoodVsInverse(
        &self, matrices: &[LikelihoodMatrix<'_>], alleles: &[InverseAllele<'_>],
        allele: &InverseAllele<'_>,
    ) -> HtsResult<i32> {
        let inverse = allele.of(true)?;
        let index = |wanted: &InverseAllele<'_>| {
            alleles.iter().position(|row| wanted.equals(Some(row))).ok_or_else(|| {
                exception("java.lang.IllegalArgumentException", "Allele is absent from the source likelihoods")
            })
        };
        let inverseIndex = index(&inverse)?;
        let directIndex = index(allele)?;
        if matrices.len() != self.ploidy.numberOfSamples() as usize {
            return Err(exception("java.lang.IllegalArgumentException", "Sample count does not match the ploidy model"));
        }
        let mut minimum = None;
        for (i, matrix) in matrices.iter().enumerate() {
            if matrix.rows().len() != alleles.len() {
                return Err(exception("java.lang.IllegalArgumentException", "Allele count must match the source matrix"));
            }
            // IndexedAlleleList puts the inverse first regardless of the
            // input matrix order. The remaining rows do not enter this model.
            let rows = [matrix.rows()[inverseIndex], matrix.rows()[directIndex]];
            let pair = LikelihoodMatrix::new(&rows, matrix.evidenceCount())
                .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
            let ploidy = self.ploidy.samplePloidy(i as i32).map_err(sampleError)?;
            let likelihood = log10GenotypeLikelihoods(ploidy, pair).map_err(|e| Failure(3, e))?;
            let values = likelihood.getAsPLs()
                .map_err(|e| Failure(3, match e.getMessage() {
                    Some(msg) => format!("{}: {msg}", e.className()),
                    None => e.className().into(),
                }))?
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            let score = scoreSample(&values)?;
            minimum = Some(i32::min(minimum.unwrap_or(i32::MAX), score));
        }
        minimum.ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))
    }
}

fn scoreSample(pls: &[i32]) -> HtsResult<i32> {
    // The original code indexes the first three PLs even for non-diploid samples.
    let [hom, het, alt, ..] = pls else {
        return Err(exception("java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {} out of bounds for length {}", pls.len().max(1), pls.len())));
    };
    Ok(het.wrapping_sub(*hom).min(alt.wrapping_sub(*hom)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{homogeneous_ploidy_model::HomogeneousPloidyModel, indexed_sample_list::IndexedSampleList};
    use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

    #[test]
    fn uses_first_three_pls_and_rejects_short_vectors() {
        assert_eq!(scoreSample(&[0, 18, 32]).unwrap(), 18);
        assert_eq!(scoreSample(&[25, 8, 0]).unwrap(), -25);
        assert_eq!(scoreSample(&[12, 9, 12, 0]).unwrap(), -3);
        assert!(scoreSample(&[0, 3]).unwrap_err().1.contains("Index 2 out of bounds"));
    }

    #[test]
    fn scores_each_sample_before_taking_the_minimum() {
        let samples = IndexedSampleList::fromArray(Some(&[Some(vec![65u16].into()), Some(vec![66u16].into())])).unwrap();
        let model = HomogeneousPloidyModel::new(Some(&samples), 2).unwrap();
        let filter = AlleleFilteringHC::new(&model);
        let a = Allele::create(b"C", false).unwrap();
        let direct = InverseAllele::from(&a);
        let inverse = direct.of(true).unwrap();
        let high = [0.0_f64];
        let low = [-2.0_f64];
        let rows1 = [&high[..], &low[..]];
        let rows2 = [&low[..], &high[..]];
        let first = LikelihoodMatrix::new(&rows1, 1).unwrap();
        let second = LikelihoodMatrix::new(&rows2, 1).unwrap();
        let forward = [direct.clone(), inverse.clone()];
        let reverse = [inverse, direct.clone()];
        assert_eq!(filter.getAlleleLikelihoodVsInverse(&[first, second], &forward, &direct).unwrap(), -20);
        assert_eq!(filter.getAlleleLikelihoodVsInverse(&[second, first], &reverse, &direct).unwrap(), -20);
        assert_eq!(filter.getAlleleLikelihoodVsInverse(&[second, second], &forward, &direct).unwrap(), 3);
        assert!(filter.getAlleleLikelihoodVsInverse(&[first], &forward, &direct).is_err());
    }
}

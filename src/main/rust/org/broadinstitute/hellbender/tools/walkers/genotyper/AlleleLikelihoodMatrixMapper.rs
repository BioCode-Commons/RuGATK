//! Borrow the active columns in target allele order, without copying likelihood values.
#![allow(non_snake_case)]
use crate::{
    allele_list::invalid, allele_list_permutation::AlleleListPermutation,
    genotyping_data::SampleMatrix, likelihood_matrix::LikelihoodMatrix, reference_types::HtsResult,
};

pub struct AlleleLikelihoodMatrixMapper<'a> {
    permutation: &'a dyn AlleleListPermutation,
}
impl<'a> AlleleLikelihoodMatrixMapper<'a> {
    pub fn new(permutation: &'a dyn AlleleListPermutation) -> Self {
        Self { permutation }
    }
    pub fn mapAlleles<'r, 'm>(
        &self,
        original: SampleMatrix<'r>,
        rows: &'m mut Vec<&'r [f64]>,
    ) -> HtsResult<LikelihoodMatrix<'m>>
    where
        'r: 'm,
    {
        rows.clear();
        let width = original.evidence.len();
        let active = |row: &'r Vec<f64>| {
            row.get(..width)
                .ok_or_else(|| invalid("likelihood matrix row length differs from evidence count"))
        };
        if self.permutation.isNonPermuted() {
            for row in original
                .values
                .iter()
                .take(self.permutation.toSize() as usize)
            {
                rows.push(active(row)?);
            }
        } else {
            for i in 0..self.permutation.toSize() {
                let index = self.permutation.fromIndex(i)? as usize;
                let row = original
                    .values
                    .get(index)
                    .ok_or_else(|| invalid("alleleIndex"))?;
                rows.push(active(row)?);
            }
        }
        if rows.len() != self.permutation.toSize() as usize {
            return Err(invalid("alleleIndex"));
        }
        LikelihoodMatrix::new(rows, width as i32).map_err(invalid)
    }
}

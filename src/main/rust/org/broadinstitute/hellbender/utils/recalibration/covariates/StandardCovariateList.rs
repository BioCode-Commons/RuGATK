//! BQSR population order for the four standard GATK covariates.
#![allow(non_snake_case)]
use crate::{
    context_covariate::ContextCovariate,
    covariate::Covariate,
    cycle_covariate::{CycleCovariate, CycleLimit, ReadCycle},
    per_read_covariate_matrix::{MatrixError, MatrixStorage, PerReadCovariateMatrix},
    quality_score_covariate::QualityScoreCovariate,
    read_group_covariate::ReadGroupCovariate,
};
use std::{borrow::Cow, hash::Hash};

pub struct IndelQualities<'a> {
    pub insertion: Cow<'a, [u8]>,
    pub deletion: Cow<'a, [u8]>,
}
pub struct QualityInputs<'a> {
    pub count: i32,
    pub bases: Cow<'a, [u8]>,
    pub indels: Option<IndelQualities<'a>>,
}
pub struct ContextInputs<B> {
    pub original_length: i32,
    pub stranded_clipped_bases: B,
}

/// Access each source only when that covariate is reached. Any error stops subsequent columns.
pub trait StandardRead<T> {
    type ContextBases: AsRef<[u8]>;
    type Error: From<MatrixError> + From<CycleLimit>;
    fn length(&mut self) -> Result<i32, Self::Error>;
    fn group_identifier(&mut self) -> Result<T, Self::Error>;
    fn quality_inputs(&mut self, record_indels: bool) -> Result<QualityInputs<'_>, Self::Error>;
    fn context_inputs(&mut self) -> Result<ContextInputs<Self::ContextBases>, Self::Error>;
    fn context_reverse(&mut self) -> Result<bool, Self::Error>;
    fn cycle_inputs(&mut self) -> Result<ReadCycle, Self::Error>;
}
pub struct StandardCovariateList<T> {
    pub read_group: ReadGroupCovariate<T>,
    pub context: ContextCovariate,
    pub cycle: CycleCovariate,
}
impl<T: Eq + Hash + Clone> StandardCovariateList<T> {
    pub const SIZE: i32 = 4;
    pub fn populatePerReadCovariateMatrix<
        M: Clone,
        R: StandardRead<T>,
        S: MatrixStorage<Cube = M>,
    >(
        &self,
        read: &mut R,
        table: &mut PerReadCovariateMatrix<M>,
        recordIndelValues: bool,
        storage: &mut S,
    ) -> Result<(), R::Error>
    where
        R::Error: From<S::Error>,
    {
        for i in 0..Self::SIZE {
            table.setCovariateIndex(i);
            let add = |m, ins, del, offset| {
                table
                    .addCovariate(m, ins, del, offset, storage)
                    .map_err(R::Error::from)
            };
            match i {
                0 => Covariate::<T>::recordValues(&self.read_group, read, recordIndelValues, add)?,
                1 => Covariate::<T>::recordValues(&QualityScoreCovariate, read, recordIndelValues, add)?,
                2 => Covariate::<T>::recordValues(&self.context, read, recordIndelValues, add)?,
                _ => Covariate::<T>::recordValues(&self.cycle, read, recordIndelValues, add)?,
            }
        }
        Ok(())
    }
}

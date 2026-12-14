//! BQSR population order for the four standard GATK covariates.
#![allow(non_snake_case)]
use crate::{
    context_covariate::ContextCovariate,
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
fn quality<E: From<MatrixError>>(data: &[u8], index: i32) -> Result<i8, E> {
    data.get(index as usize).map(|&v| v as i8).ok_or_else(|| {
        MatrixError::IndexOutOfBounds {
            index,
            length: data.len(),
        }
        .into()
    })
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
            let mut add = |m, ins, del, offset| {
                table
                    .addCovariate(m, ins, del, offset, storage)
                    .map_err(R::Error::from)
            };
            match i {
                0 => {
                    let id = read.group_identifier()?;
                    self.read_group.recordValues(
                        &id,
                        || read.length(),
                        recordIndelValues,
                        &mut add,
                    )?;
                }
                1 => {
                    let input = read.quality_inputs(recordIndelValues)?;
                    let indels = input.indels.as_ref().map(|q| {
                        move |i| {
                            Ok((
                                quality::<R::Error>(&q.insertion, i)?,
                                quality::<R::Error>(&q.deletion, i)?,
                            ))
                        }
                    });
                    QualityScoreCovariate::recordValues(
                        input.count,
                        |i| quality::<R::Error>(&input.bases, i),
                        indels,
                        &mut add,
                    )?;
                }
                2 => {
                    let input = read.context_inputs()?;
                    self.context.record_values_with_strand(
                        input.original_length,
                        input.stranded_clipped_bases.as_ref(),
                        || read.context_reverse(),
                        recordIndelValues,
                        &mut add,
                    )?;
                }
                _ => {
                    let input = read.cycle_inputs()?;
                    self.cycle
                        .recordValues(&input, recordIndelValues, &mut add)?;
                }
            }
        }
        Ok(())
    }
}

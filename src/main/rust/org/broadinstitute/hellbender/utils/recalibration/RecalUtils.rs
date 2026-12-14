//! Per-read BQSR covariate computation from GATK RecalUtils.
use crate::{
    covariate_key_cache::CovariateKeyCache,
    per_read_covariate_matrix::{MatrixStorage, PerReadCovariateMatrix},
    standard_covariate_list::{StandardCovariateList, StandardRead},
};
use std::hash::Hash;
#[allow(non_snake_case)]
pub fn computeCovariates<T: Eq + Hash + Clone, R: StandardRead<T>, S: MatrixStorage>(
    read: &mut R,
    covariates: &StandardCovariateList<T>,
    recordIndelValues: bool,
    keyCache: Option<&mut CovariateKeyCache<S::Cube>>,
    storage: &mut S,
) -> Result<PerReadCovariateMatrix<S::Cube>, R::Error>
where
    R::Error: From<S::Error>,
{
    let mut table = PerReadCovariateMatrix::new(
        read.length()?,
        StandardCovariateList::<T>::SIZE,
        keyCache,
        storage,
    )?;
    covariates.populatePerReadCovariateMatrix(read, &mut table, recordIndelValues, storage)?;
    Ok(table)
}

use crate::{
    recal_datum::{DatumError, RecalDatum},
    recalibration_tables::TableAccess,
};

pub fn increment_or_create(
    slot: &mut Option<RecalDatum>,
    qual: i8,
    error: f64,
) -> Result<(), DatumError> {
    match slot {
        Some(datum) => datum.increment(1, error),
        None => *slot = Some(RecalDatum::new(1, error, qual)?),
    }
    Ok(())
}

#[allow(non_snake_case)]
pub fn incrementDatum3keys<T: TableAccess>(
    tables: &mut T,
    table: T::Table,
    qual: i8,
    error: f64,
    keys: [i32; 3],
) -> Result<(), T::Error> {
    tables.update(table, &keys, qual, error)
}

#[allow(non_snake_case)]
pub fn incrementDatum4keys<T: TableAccess>(
    tables: &mut T,
    table: T::Table,
    qual: i8,
    error: f64,
    keys: [i32; 4],
) -> Result<(), T::Error> {
    tables.update(table, &keys, qual, error)
}

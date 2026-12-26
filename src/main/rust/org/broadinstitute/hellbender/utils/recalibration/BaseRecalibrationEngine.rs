//! Update the quality-score and optional tables in GATK offset/event/covariate order.
#![allow(non_snake_case)]
#[cfg(feature = "jvm-free")]
#[path = "BaseRecalibrationEngine/native.rs"]
pub(crate) mod native;
use crate::{
    event_type::EventType,
    per_read_covariate_matrix::{MatrixError, MatrixStorage, PerReadCovariateMatrix},
    read_recalibration_info::ReadRecalibrationInfo,
    recal_utils::{incrementDatum3keys, incrementDatum4keys},
    recalibration_tables::TableAccess,
};

/// Reads one covariate from the row previously obtained from the same matrix.
pub trait CovariateRows: MatrixStorage {
    fn key(&mut self, row: &Self::Row, index: i32) -> Result<i32, Self::Error>;
}

impl CovariateRows for crate::per_read_covariate_matrix::NativeArrays {
    fn key(&mut self, row: &Self::Row, index: i32) -> Result<i32, MatrixError> {
        row.as_ref().ok_or(MatrixError::NullRow)?.get(index)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Finalized;

pub struct BaseRecalibrationEngine<'a, T> {
    pub finalized: bool,
    pub recalTables: &'a mut T,
    pub nCovariates: i32,
    pub cachedEventTypes: &'a [EventType],
}

impl<T: TableAccess> BaseRecalibrationEngine<'_, T> {
    pub fn updateRecalTablesForRead<S: CovariateRows>(
        &mut self,
        readLength: i32,
        info: &ReadRecalibrationInfo<'_>,
        matrix: &PerReadCovariateMatrix<S::Cube>,
        storage: &mut S,
    ) -> Result<(), T::Error>
    where
        T::Error: From<S::Error> + From<MatrixError> + From<Finalized>,
    {
        if self.finalized {
            return Err(Finalized.into());
        }
        let qualityScoreTable = self.recalTables.getQualityScoreTable();
        for offset in 0..readLength {
            if info.skip(offset)? {
                continue;
            }
            for &eventType in self.cachedEventTypes {
                let row = matrix.getCovariatesAtOffset(offset, Some(eventType), storage)?;
                let eventIndex = eventType as i32;
                let qual = info.getQual(eventType, offset)?;
                let isError = info.getErrorFraction(eventType, offset)?;
                let readGroup = storage.key(&row, 0)?;
                let baseQuality = storage.key(&row, 1)?;
                incrementDatum3keys(
                    self.recalTables,
                    qualityScoreTable,
                    qual,
                    isError,
                    [readGroup, baseQuality, eventIndex],
                )?;
                for i in 2..self.nCovariates {
                    let specialCovariate = storage.key(&row, i)?;
                    if specialCovariate >= 0 {
                        let table = self.recalTables.getTable(i)?;
                        incrementDatum4keys(
                            self.recalTables,
                            table,
                            qual,
                            isError,
                            [readGroup, baseQuality, specialCovariate, eventIndex],
                        )?;
                    }
                }
            }
        }
        Ok(())
    }
}

//! The ordered quality-score and additional table handles used during a read update.
#![allow(non_snake_case)]
use crate::recal_datum::DatumError;

/// Sparse keys in the report's typed column order. In particular a quality
/// is an integer whereas cycles and contexts occupy the same string column.
#[cfg(feature = "jvm-free")]
#[derive(PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct ReportKey {
    pub(crate) readGroup: Vec<u16>,
    pub(crate) quality: u8,
    pub(crate) covariateValue: String,
    pub(crate) covariateName: String,
    pub(crate) event: char,
}
#[cfg(feature = "jvm-free")]
pub(crate) type ReportTable = std::collections::BTreeMap<ReportKey, crate::recal_datum::RecalDatum>;

/// A table can refer to genuine externally-owned datum objects, including existing aliases.
pub trait TableAccess {
    type Table: Copy;
    type Error: From<DatumError>;
    fn getQualityScoreTable(&self) -> Self::Table;
    fn getTable(&self, index: i32) -> Result<Self::Table, Self::Error>;
    fn update(
        &mut self,
        table: Self::Table,
        keys: &[i32],
        qual: i8,
        error: f64,
    ) -> Result<(), Self::Error>;
}

/// Hold the same handles as the upstream special table field and ordered allTables list.
pub struct RecalibrationTables<T> {
    qualityScoreTable: T,
    allTables: Vec<T>,
}

impl<T> RecalibrationTables<T> {
    pub fn from_tables(qualityScoreTable: T, allTables: Vec<T>) -> Self {
        Self {
            qualityScoreTable,
            allTables,
        }
    }
    pub fn getQualityScoreTable(&self) -> &T {
        &self.qualityScoreTable
    }
    pub fn getTable(
        &self,
        index: i32,
    ) -> Result<&T, crate::per_read_covariate_matrix::MatrixError> {
        self.allTables.get(index as usize).ok_or(
            crate::per_read_covariate_matrix::MatrixError::IndexOutOfBounds {
                index,
                length: self.allTables.len(),
            },
        )
    }
}

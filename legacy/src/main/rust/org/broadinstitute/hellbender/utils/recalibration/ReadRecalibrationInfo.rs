//! Per-offset reads of the arrays captured by ReadRecalibrationInfo.
#![allow(non_snake_case)]
use crate::{event_type::EventType, per_read_covariate_matrix::MatrixError};

pub struct ReadRecalibrationInfo<'a> {
    pub skips: &'a [bool],
    pub baseQuals: &'a [u8],
    pub insertionQuals: Option<&'a [u8]>,
    pub deletionQuals: Option<&'a [u8]>,
    pub errors: [&'a [f64]; 3],
}

pub fn array_element<T: Copy>(values: &[T], offset: i32) -> Result<T, MatrixError> {
    values
        .get(offset as usize)
        .copied()
        .ok_or(MatrixError::IndexOutOfBounds {
            index: offset,
            length: values.len(),
        })
}

impl ReadRecalibrationInfo<'_> {
    pub fn skip(&self, offset: i32) -> Result<bool, MatrixError> {
        array_element(self.skips, offset)
    }

    pub fn getQual(&self, event: EventType, offset: i32) -> Result<i8, MatrixError> {
        let values = match event {
            EventType::BASE_SUBSTITUTION => Some(self.baseQuals),
            EventType::BASE_INSERTION => self.insertionQuals,
            EventType::BASE_DELETION => self.deletionQuals,
        };
        values.map_or(Ok(45), |a| array_element(a, offset).map(|b| b as i8))
    }

    pub fn getErrorFraction(&self, event: EventType, offset: i32) -> Result<f64, MatrixError> {
        array_element(self.errors[event as usize], offset)
    }
}

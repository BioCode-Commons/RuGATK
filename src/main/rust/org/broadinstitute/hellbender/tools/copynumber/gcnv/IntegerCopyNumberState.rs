#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument, failure::HtsResult,
    germline_cnv_naming_constants::COPY_NUMBER_TABLE_COLUMN_PREFIX,
};
use std::fmt;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct IntegerCopyNumberState(i32);
impl IntegerCopyNumberState {
    pub fn new(copyNumber: i32) -> HtsResult<Self> {
        if copyNumber < 0 {
            return Err(illegalArgument(
                "The integer copy number state must be non-negative.",
            ));
        }
        Ok(Self(copyNumber))
    }
    pub fn getCopyNumber(self) -> i32 {
        self.0
    }
    pub fn compareTo(self, other: Self) -> i32 {
        self.0 - other.0
    }
    pub fn hashCode(self) -> i32 {
        self.0
    }
    pub fn toString(self) -> String {
        self.to_string()
    }
}
impl fmt::Display for IntegerCopyNumberState {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{COPY_NUMBER_TABLE_COLUMN_PREFIX}{}", self.0)
    }
}

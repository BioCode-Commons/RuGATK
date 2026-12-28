//! Receives two existing counts without accessing records.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

pub struct ReadCounts<'a> {
    pub total: &'a mut dyn FnMut() -> Result<i64, Failure>,
    pub mapped: &'a mut dyn FnMut() -> Result<i64, Failure>,
}

pub trait PSScoreLogger {
    fn logReadCounts(&mut self, reads: Option<ReadCounts<'_>>) -> HtsResult<()>;
    fn close(&mut self) -> HtsResult<()>;
}

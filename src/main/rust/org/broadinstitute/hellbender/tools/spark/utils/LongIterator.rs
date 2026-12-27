//! Primitive long traversal with the same exhaustion and removal contract as GATK.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

pub trait LongIterator {
    fn hasNext(&mut self) -> bool;

    fn next(&mut self) -> HtsResult<i64>;

    fn remove(&mut self) -> HtsResult<()> {
        Err(Failure(3, "java.lang.UnsupportedOperationException: remove".into()))
    }
}

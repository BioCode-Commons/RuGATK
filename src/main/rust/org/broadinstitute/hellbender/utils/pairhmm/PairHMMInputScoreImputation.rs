//! A read-backed view. Each accessor returns an independent byte array.
#![allow(non_snake_case)]
use crate::failure::HtsResult;

pub trait PairHMMInputScoreImputation {
    fn delOpenPenalties(&self) -> HtsResult<Vec<u8>>;
    fn insOpenPenalties(&self) -> HtsResult<Vec<u8>>;
    fn gapContinuationPenalties(&self) -> HtsResult<Vec<u8>>;
}

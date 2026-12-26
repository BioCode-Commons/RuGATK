//! Cluster likelihood and responsibility updates in FilterMutectCalls.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, somatic_datum::Datum};

pub trait AlleleFractionCluster {
    fn correctedLogLikelihood(&self, datum: &Datum) -> f64;
    fn logLikelihood(&self, totalCount: i32, altCount: i32) -> HtsResult<f64>;
    fn learn(&mut self, data: &[Datum], responsibilities: &[f64]) -> HtsResult<()>;
    fn toString(&self) -> String;
}

pub(crate) fn responsibility(responsibilities: &[f64], i: usize) -> HtsResult<f64> {
    responsibilities.get(i).copied().ok_or_else(|| {
        crate::queryname_sam::exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!(
                "Index {i} out of bounds for length {}",
                responsibilities.len()
            ),
        )
    })
}

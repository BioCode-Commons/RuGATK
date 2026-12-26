//! MatrixSummaryUtils.java, represented as rows of a rectangular real matrix.
#![allow(non_snake_case)]
use commons_math::inference::{Percentile, Variance};

pub(crate) fn median(values: &[f64]) -> f64 {
    let mut sorted: Vec<_> = values.iter().copied().filter(|v| !v.is_nan()).collect();
    sorted.sort_unstable_by(f64::total_cmp);
    Percentile::new(50.)
        .expect("valid percentile")
        .evaluate_sorted(&sorted)
}

pub fn getColumnMedians(matrix: &[&[f64]]) -> Vec<f64> {
    let Some(row) = matrix.first() else {
        return Vec::new();
    };
    (0..row.len())
        .map(|i| {
            let column: Vec<_> = matrix.iter().map(|values| values[i]).collect();
            median(&column)
        })
        .collect()
}

pub fn getRowMedians(matrix: &[&[f64]]) -> Vec<f64> {
    matrix.iter().map(|row| median(row)).collect()
}

pub fn getRowVariances(matrix: &[&[f64]]) -> Vec<f64> {
    matrix
        .iter()
        .map(|row| {
            // Java squares StandardDeviation.evaluate, including the intermediate rounding.
            let deviation = Variance::evaluate(row).sqrt();
            deviation * deviation
        })
        .collect()
}

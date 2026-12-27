//! Compact decomposition and pseudoinverse in the upstream getter order.
#![allow(non_snake_case)]
pub trait SVD {
    fn getV(&self) -> &[Vec<f64>];
    fn getU(&self) -> &[Vec<f64>];
    fn getPinv(&self) -> &[Vec<f64>];
    fn getSingularValues(&self) -> &[f64];
}

#![allow(non_snake_case)]
use crate::svd::SVD;

pub struct SimpleSVD {
    v: Vec<Vec<f64>>,
    u: Vec<Vec<f64>>,
    singularValues: Vec<f64>,
    pinv: Vec<Vec<f64>>,
}

impl SimpleSVD {
    pub fn new(
        u: Vec<Vec<f64>>,
        singularValues: Vec<f64>,
        v: Vec<Vec<f64>>,
        pinv: Vec<Vec<f64>>,
    ) -> Self {
        Self {
            v,
            u,
            singularValues,
            pinv,
        }
    }
}

impl SVD for SimpleSVD {
    fn getV(&self) -> &[Vec<f64>] {
        &self.v
    }
    fn getU(&self) -> &[Vec<f64>] {
        &self.u
    }
    fn getSingularValues(&self) -> &[f64] {
        &self.singularValues
    }
    fn getPinv(&self) -> &[Vec<f64>] {
        &self.pinv
    }
}

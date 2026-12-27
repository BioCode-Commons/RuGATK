#![allow(non_snake_case)]
use crate::{failure::HtsResult, simple_svd::SimpleSVD};

pub trait SingularValueDecomposer {
    fn createSVD(&self, m: Option<&[Vec<f64>]>) -> HtsResult<SimpleSVD>;
}

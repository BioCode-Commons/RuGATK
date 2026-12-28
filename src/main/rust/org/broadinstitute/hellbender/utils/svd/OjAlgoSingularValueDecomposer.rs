//! Adapter for the real compact decomposition used by GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, queryname_sam::exception, simple_svd::SimpleSVD,
    singular_value_decomposer::SingularValueDecomposer,
};
use rupicard_ojalgo::SingularValue;

pub struct OjAlgoSingularValueDecomposer;

impl SingularValueDecomposer for OjAlgoSingularValueDecomposer {
    fn createSVD(&self, m: Option<&[Vec<f64>]>) -> HtsResult<SimpleSVD> {
        let m = m.ok_or_else(|| {
            exception("java.lang.IllegalArgumentException", "Cannot create SVD on a null matrix.")
        })?;
        let svd = SingularValue::compute(m)
            .map_err(|message| exception("java.lang.IllegalArgumentException", message))?;
        let (u, singular_values, v, pinv) = svd.into_factors();
        Ok(SimpleSVD::new(u, singular_values, v, pinv))
    }
}

//! The explicit Apache Commons Math backend. The GATK SVDFactory
//! selects ojAlgo or Spark and has a separate contract.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, queryname_sam::exception, simple_svd::SimpleSVD,
    singular_value_decomposer::SingularValueDecomposer,
};
use commons_math::linear::SingularValueDecomposition;

pub struct ApacheSingularValueDecomposer;

impl SingularValueDecomposer for ApacheSingularValueDecomposer {
    fn createSVD(&self, m: Option<&[Vec<f64>]>) -> HtsResult<SimpleSVD> {
        let m = m.ok_or_else(|| {
            exception(
                "java.lang.IllegalArgumentException",
                "Cannot create SVD on a null matrix.",
            )
        })?;
        let svd = SingularValueDecomposition::new(m.to_vec())
            .map_err(|message| exception("java.lang.IllegalArgumentException", message))?;
        let pinv = svd.getSolver().getInverse();
        let (u, singularValues, v) = svd.into_factors();
        Ok(SimpleSVD::new(u, singularValues, v, pinv))
    }
}

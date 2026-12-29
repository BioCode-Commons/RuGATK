#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, oj_algo_singular_value_decomposer::OjAlgoSingularValueDecomposer,
    queryname_sam::exception, simple_svd::SimpleSVD,
    singular_value_decomposer::SingularValueDecomposer, spark_converter::SparkContext,
    spark_singular_value_decomposer::SparkSingularValueDecomposer,
};

pub struct SVDFactory;

impl SVDFactory {
    pub fn createSVD(m: Option<&[Vec<f64>]>) -> HtsResult<SimpleSVD> {
        let m = m.ok_or_else(|| {
            exception("java.lang.IllegalArgumentException", "Cannot perform SVD on a null.")
        })?;
        Self::createSVDWithContext(Some(m), None)
    }

    /// The two-argument overload in GATK 4.7 selects ojAlgo for a null context.
    pub fn createSVDWithContext(
        m: Option<&[Vec<f64>]>, ctx: Option<&dyn SparkContext>,
    ) -> HtsResult<SimpleSVD> {
        let m = m.ok_or_else(|| {
            exception("java.lang.IllegalArgumentException", "Cannot create SVD from a null matrix.")
        })?;
        match ctx {
            None => OjAlgoSingularValueDecomposer.createSVD(Some(m)),
            Some(sc) => SparkSingularValueDecomposer::new(Some(sc))?.createSVD(Some(m)),
        }
    }
}

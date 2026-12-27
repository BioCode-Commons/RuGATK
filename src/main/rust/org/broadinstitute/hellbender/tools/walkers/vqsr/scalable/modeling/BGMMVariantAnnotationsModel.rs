#![allow(non_snake_case)]
//! The reference release deliberately rejects these requests. There is no
//! Java-trained BGMM object or serialized state in GATK 4.7.0.0.
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    variant_annotations_model::VariantAnnotationsModel,
};
use std::path::Path;

pub(super) fn not_implemented() -> Failure {
    exception(
        "org.apache.commons.lang3.NotImplementedException",
        "BGMM module will be implemented in separate PR.",
    )
}

pub enum BGMMVariantAnnotationsModel {}
impl BGMMVariantAnnotationsModel {
    pub fn new(_hyperparametersJSONFile: &Path) -> HtsResult<Self> {
        Err(not_implemented())
    }
}
impl VariantAnnotationsModel for BGMMVariantAnnotationsModel {
    fn trainAndSerialize(
        &self,
        _trainingAnnotationsFile: &Path,
        _unlabeledAnnotationsFile: Option<&Path>,
        _outputPrefix: &str,
    ) -> HtsResult<()> {
        Err(not_implemented())
    }
}

pub struct Preprocesser;
impl Preprocesser {
    pub fn transform(&self, _data: &[Vec<f64>]) -> HtsResult<Vec<Vec<f64>>> {
        Err(not_implemented())
    }
}

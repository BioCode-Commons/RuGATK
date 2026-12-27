#![allow(non_snake_case)]
//! No Java object stream is read. In GATK 4.7.0.0 even deserialize
//! throws before opening the file.
use crate::{
    bayesian_gaussian_mixture_modeller::BayesianGaussianMixtureModeller,
    bgmm_variant_annotations_model::{not_implemented, Preprocesser},
    failure::HtsResult,
    hdf5_file::HDF5File,
    labeled_variant_annotations_data::LabeledVariantAnnotationsData as Data,
    variant_annotations_scorer::VariantAnnotationsScorer,
    variant_walker_base_native::internal,
};
use std::path::Path;

pub const BGMM_SCORER_SER_SUFFIX: &str = ".bgmmScorer.ser";
pub enum BGMMVariantAnnotationsScorer {}
impl BGMMVariantAnnotationsScorer {
    pub fn new(
        _annotationNames: &[String],
        _preprocesser: Option<&Preprocesser>,
        _bgmm: Option<&BayesianGaussianMixtureModeller>,
    ) -> HtsResult<Self> {
        Err(not_implemented())
    }
    pub fn preprocess(&self, _annotations: &[Vec<f64>]) -> HtsResult<Vec<Vec<f64>>> {
        Err(not_implemented())
    }
    pub fn serialize(&self, _scorerFile: &Path) -> HtsResult<()> {
        Err(not_implemented())
    }
    pub fn deserialize(_scorerFile: &Path) -> HtsResult<Self> {
        Err(not_implemented())
    }

    pub fn preprocessAnnotationsWithBGMMAndWriteHDF5(
        _annotationNames: &[String],
        outputPrefix: &str,
        labeledTrainingAndVariantTypeAnnotationsFile: &Path,
    ) -> HtsResult<()> {
        // The validation read precedes deserialize and so has distinct
        // failure behavior. All output creation in Java is unreachable.
        let input = labeledTrainingAndVariantTypeAnnotationsFile;
        let file = HDF5File::open(input).map_err(internal)?;
        let _rawAnnotations = Data::readAnnotations(&file, input)?;
        Self::deserialize(Path::new(&format!(
            "{outputPrefix}{BGMM_SCORER_SER_SUFFIX}"
        )))
        .map(|never| match never {})
    }
}
impl VariantAnnotationsScorer for BGMMVariantAnnotationsScorer {
    fn score(&self, _inputAnnotationsFile: &Path, _outputScoresFile: &Path) -> HtsResult<()> {
        Err(not_implemented())
    }
}

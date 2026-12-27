#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    python_script_executor::PythonScriptExecutor,
    variant_annotations_model::{absolute, canonical},
    variant_annotations_scorer::VariantAnnotationsScorer,
};
use std::path::{Path, PathBuf};
pub const PYTHON_SCORER_PKL_SUFFIX: &str = ".scorer.pkl";
pub struct PythonVariantAnnotationsScorer {
    pythonScriptFile: PathBuf,
    scorerPklFile: PathBuf,
}
impl PythonVariantAnnotationsScorer {
    pub fn new(pythonScriptFile: PathBuf, scorerPklFile: PathBuf) -> Self {
        Self {
            pythonScriptFile,
            scorerPklFile,
        }
    }
    fn composePythonArguments(
        annotationsFile: &Path,
        scorerPklFile: &Path,
        outputScoresFile: &Path,
    ) -> HtsResult<Vec<String>> {
        Ok(vec![
            format!("--annotations_file={}", canonical(annotationsFile)?),
            format!("--scorer_pkl_file={}", canonical(scorerPklFile)?),
            format!("--output_scores_file={}", canonical(outputScoresFile)?),
        ])
    }
}
impl VariantAnnotationsScorer for PythonVariantAnnotationsScorer {
    fn score(&self, inputAnnotationsFile: &Path, outputScoresFile: &Path) -> HtsResult<()> {
        let mut executor = PythonScriptExecutor::new(true)?;
        let script = absolute(&self.pythonScriptFile)?;
        let args = Self::composePythonArguments(
            inputAnnotationsFile,
            &self.scorerPklFile,
            outputScoresFile,
        )?;
        executor
            .executeScript(&script.to_string_lossy(), &[], &args)
            .map(|_| ())
    }
}

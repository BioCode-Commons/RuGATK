#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    python_script_executor::PythonScriptExecutor,
    variant_annotations_model::{absolute, canonical, VariantAnnotationsModel},
};
use std::path::{Path, PathBuf};
pub struct PythonVariantAnnotationsModel {
    pythonScriptFile: PathBuf,
    hyperparametersJSONFile: PathBuf,
}
impl PythonVariantAnnotationsModel {
    pub fn new(pythonScriptFile: PathBuf, hyperparametersJSONFile: PathBuf) -> Self {
        Self {
            pythonScriptFile,
            hyperparametersJSONFile,
        }
    }
    fn composePythonArguments(
        annotationsFile: &Path,
        unlabeledAnnotationsFile: Option<&Path>,
        hyperparametersJSONFile: &Path,
        outputPrefix: &str,
    ) -> HtsResult<Vec<String>> {
        let mut args = vec![
            format!("--annotations_file={}", canonical(annotationsFile)?),
            format!(
                "--hyperparameters_json_file={}",
                canonical(hyperparametersJSONFile)?
            ),
            format!("--output_prefix={outputPrefix}"),
        ];
        if let Some(f) = unlabeledAnnotationsFile {
            args.push(format!("--unlabeled_annotations_file={}", canonical(f)?));
        }
        Ok(args)
    }
}
impl VariantAnnotationsModel for PythonVariantAnnotationsModel {
    fn trainAndSerialize(
        &self,
        trainingAnnotationsFile: &Path,
        unlabeledAnnotationsFile: Option<&Path>,
        outputPrefix: &str,
    ) -> HtsResult<()> {
        let mut executor = PythonScriptExecutor::new(true)?;
        let script = absolute(&self.pythonScriptFile)?;
        let args = Self::composePythonArguments(
            trainingAnnotationsFile,
            unlabeledAnnotationsFile,
            &self.hyperparametersJSONFile,
            outputPrefix,
        )?;
        executor
            .executeScript(&script.to_string_lossy(), &[], &args)
            .map(|_| ())
    }
}

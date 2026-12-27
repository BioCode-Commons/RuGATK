//! Calling priors passed to the GATK germline CNV inference scripts.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_formats_utils::formatDouble, failure::HtsResult, germline_cnv_caller::RunMode,
    hybrid_advi_argument_collection::scientific,
};
use std::collections::HashSet;
pub const P_ALT_LONG_NAME: &str = "p-alt";
pub const P_ACTIVE_LONG_NAME: &str = "p-active";
pub const CNV_COHERENCE_LENGTH_LONG_NAME: &str = "cnv-coherence-length";
pub const CLASS_COHERENCE_LENGTH_LONG_NAME: &str = "class-coherence-length";
pub const MAX_COPY_NUMBER_LONG_NAME: &str = "max-copy-number";
const HIDDEN_ARGS_CASE_MODE: [&str; 2] = [P_ACTIVE_LONG_NAME, CLASS_COHERENCE_LENGTH_LONG_NAME];

#[derive(Clone, Debug)]
pub struct GermlineCallingArgumentCollection {
    pub pAlt: f64,
    pub pActive: f64,
    pub cnvCoherenceLength: f64,
    pub classCoherenceLength: f64,
    pub maxCopyNumber: i32,
}
impl Default for GermlineCallingArgumentCollection {
    fn default() -> Self {
        Self {
            pAlt: 5e-4,
            pActive: 1e-1,
            cnvCoherenceLength: 10000.0,
            classCoherenceLength: 10000.0,
            maxCopyNumber: 5,
        }
    }
}
impl GermlineCallingArgumentCollection {
    pub fn generatePythonArguments(&self, runMode: RunMode) -> Vec<String> {
        let mut arguments = vec![
            format!("--p_alt={}", scientific(self.pAlt)),
            format!(
                "--cnv_coherence_length={}",
                scientific(self.cnvCoherenceLength)
            ),
            format!("--max_copy_number={}", self.maxCopyNumber),
        ];
        if runMode == RunMode::COHORT {
            arguments.push(format!("--p_active={}", formatDouble(self.pActive)));
            arguments.push(format!(
                "--class_coherence_length={}",
                formatDouble(self.classCoherenceLength)
            ));
        }
        arguments
    }
    pub fn validate(&self, explicit: &HashSet<String>, runMode: RunMode) -> HtsResult<()> {
        if runMode == RunMode::CASE {
            for name in HIDDEN_ARGS_CASE_MODE {
                if explicit.contains(name) {
                    return Err(illegalArgument(format!(
                        "Argument '--{name}' cannot be set in the CASE mode."
                    )));
                }
            }
        }
        for (value, option, label) in [
            (
                self.cnvCoherenceLength,
                CNV_COHERENCE_LENGTH_LONG_NAME,
                "Coherence length of CNV events",
            ),
            (
                self.classCoherenceLength,
                CLASS_COHERENCE_LENGTH_LONG_NAME,
                "Coherence length of CNV class domains",
            ),
            (
                self.maxCopyNumber as f64,
                MAX_COPY_NUMBER_LONG_NAME,
                "Highest allowed copy-number",
            ),
        ] {
            if !(value > 0.) {
                return Err(illegalArgument(format!(
                    "{label} ({option}) must be positive."
                )));
            }
        }
        Ok(())
    }
}

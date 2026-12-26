#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    determine_germline_contig_ploidy::RunMode, failure::HtsResult,
    hybrid_advi_argument_collection::scientific,
};

pub const MEAN_BIAS_STANDARD_DEVIATION_LONG_NAME: &str = "mean-bias-standard-deviation";
pub const MAPPING_ERROR_RATE_LONG_NAME: &str = "mapping-error-rate";
pub const GLOBAL_PSI_SCALE_LONG_NAME: &str = "global-psi-scale";
pub const SAMPLE_PSI_SCALE_LONG_NAME: &str = "sample-psi-scale";

#[derive(Clone, Debug)]
pub struct GermlineContigPloidyModelArgumentCollection {
    pub meanBiasStandardDeviation: f64,
    pub mappingErrorRate: f64,
    pub globalPsiScale: f64,
    pub samplePsiScale: f64,
}

impl Default for GermlineContigPloidyModelArgumentCollection {
    fn default() -> Self {
        Self {
            meanBiasStandardDeviation: 1.0,
            mappingErrorRate: 0.3,
            globalPsiScale: 0.001,
            samplePsiScale: 0.0001,
        }
    }
}

impl GermlineContigPloidyModelArgumentCollection {
    pub fn generatePythonArguments(&self, runMode: RunMode) -> Vec<String> {
        let mut args = vec![
            format!("--mapping_error_rate={}", scientific(self.mappingErrorRate)),
            format!("--psi_s_scale={}", scientific(self.samplePsiScale)),
        ];
        if runMode == RunMode::COHORT {
            args.push(format!(
                "--mean_bias_sd={}",
                scientific(self.meanBiasStandardDeviation)
            ));
            args.push(format!("--psi_j_scale={}", scientific(self.globalPsiScale)));
        }
        args
    }

    pub fn validate(&self) -> HtsResult<()> {
        for (value, option, label) in [
            (self.meanBiasStandardDeviation, MEAN_BIAS_STANDARD_DEVIATION_LONG_NAME,
                "Prior standard deviation of the contig-level mean coverage bias"),
            (self.mappingErrorRate, MAPPING_ERROR_RATE_LONG_NAME, "Typical mapping error rate"),
            (self.globalPsiScale, GLOBAL_PSI_SCALE_LONG_NAME, "Prior scale of contig coverage unexplained variance"),
            (self.samplePsiScale, SAMPLE_PSI_SCALE_LONG_NAME,
                "Prior scale of the sample-specific correction to the coverage unexplained variance"),
        ] {
            if !(value > 0.0) {
                return Err(illegalArgument(format!("{label} ({option}) must be positive.")));
            }
        }
        Ok(())
    }
}

//! The case model owns the training priors, including GC and bias factors.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument, failure::HtsResult,
    germline_cnv_caller::RunMode, hybrid_advi_argument_collection::scientific,
};
use std::collections::HashSet;
pub const MAX_BIAS_FACTORS_LONG_NAME: &str = "max-bias-factors";
pub const MAPPING_ERROR_RATE_LONG_NAME: &str = "mapping-error-rate";
pub const INTERVAL_PSI_SCALE_LONG_NAME: &str = "interval-psi-scale";
pub const SAMPLE_PSI_SCALE_LONG_NAME: &str = "sample-psi-scale";
pub const DEPTH_CORRECTION_TAU_LONG_NAME: &str = "depth-correction-tau";
pub const LOG_MEAN_BIAS_STANDARD_DEVIATION_LONG_NAME: &str = "log-mean-bias-standard-deviation";
pub const INIT_ARD_REL_UNEXPLAINED_VARIANCE_LONG_NAME: &str = "init-ard-rel-unexplained-variance";
pub const NUM_GC_BINS_LONG_NAME: &str = "num-gc-bins";
pub const GC_CURVE_STANDARD_DEVIATION_LONG_NAME: &str = "gc-curve-standard-deviation";
pub const COPY_NUMBER_POSTERIOR_EXPECTATION_MODE_LONG_NAME: &str =
    "copy-number-posterior-expectation-mode";
pub const ENABLE_BIAS_FACTORS_LONG_NAME: &str = "enable-bias-factors";
pub const ACTIVE_CLASS_PADDING_HYBRID_MODE_LONG_NAME: &str = "active-class-padding-hybrid-mode";
pub const NUM_SAMPLES_CR_APPROX_LONG_NAME: &str = "num-samples-copy-ratio-approx";
const HIDDEN_ARGS_CASE_MODE: [&str; 7] = [
    MAX_BIAS_FACTORS_LONG_NAME,
    INTERVAL_PSI_SCALE_LONG_NAME,
    LOG_MEAN_BIAS_STANDARD_DEVIATION_LONG_NAME,
    INIT_ARD_REL_UNEXPLAINED_VARIANCE_LONG_NAME,
    ENABLE_BIAS_FACTORS_LONG_NAME,
    NUM_GC_BINS_LONG_NAME,
    GC_CURVE_STANDARD_DEVIATION_LONG_NAME,
];
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CopyNumberPosteriorExpectationMode {
    MAP,
    EXACT,
    HYBRID,
}
impl CopyNumberPosteriorExpectationMode {
    pub fn pythonArgumentString(self) -> &'static str {
        match self {
            Self::MAP => "map",
            Self::EXACT => "exact",
            Self::HYBRID => "hybrid",
        }
    }
}
#[derive(Clone, Debug)]
pub struct GermlineDenoisingModelArgumentCollection {
    pub maxBiasFactors: i32,
    pub mappingErrorRate: f64,
    pub intervalPsiScale: f64,
    pub samplePsiScale: f64,
    pub depthCorrectionTau: f64,
    pub logMeanBiasStandardDeviation: f64,
    pub initARDRelUnexplainedVariance: f64,
    pub numGCBins: i32,
    pub gcCurveStandardDeviation: f64,
    pub copyNumberPosteriorExpectationMode: CopyNumberPosteriorExpectationMode,
    pub enableBiasFactors: bool,
    pub activeClassPaddingHybridMode: i32,
    pub numSamplesCopyRatioApprox: i32,
}
impl Default for GermlineDenoisingModelArgumentCollection {
    fn default() -> Self {
        Self {
            maxBiasFactors: 6,
            mappingErrorRate: 0.01,
            intervalPsiScale: 0.01,
            samplePsiScale: 0.01,
            depthCorrectionTau: 10000.,
            logMeanBiasStandardDeviation: 0.1,
            initARDRelUnexplainedVariance: 0.1,
            numGCBins: 20,
            gcCurveStandardDeviation: 1.,
            copyNumberPosteriorExpectationMode: CopyNumberPosteriorExpectationMode::HYBRID,
            enableBiasFactors: true,
            activeClassPaddingHybridMode: 50000,
            numSamplesCopyRatioApprox: 200,
        }
    }
}
impl GermlineDenoisingModelArgumentCollection {
    pub fn generatePythonArguments(&self, runMode: RunMode) -> Vec<String> {
        let mut arguments = vec![
            format!("--psi_s_scale={}", scientific(self.samplePsiScale)),
            format!("--mapping_error_rate={}", scientific(self.mappingErrorRate)),
            format!(
                "--depth_correction_tau={}",
                scientific(self.depthCorrectionTau)
            ),
            format!(
                "--q_c_expectation_mode={}",
                self.copyNumberPosteriorExpectationMode
                    .pythonArgumentString()
            ),
            format!(
                "--num_samples_copy_ratio_approx={}",
                self.numSamplesCopyRatioApprox
            ),
        ];
        if runMode == RunMode::COHORT {
            arguments.extend([
                format!("--max_bias_factors={}", self.maxBiasFactors),
                format!("--psi_t_scale={}", scientific(self.intervalPsiScale)),
                format!(
                    "--log_mean_bias_std={}",
                    scientific(self.logMeanBiasStandardDeviation)
                ),
                format!(
                    "--init_ard_rel_unexplained_variance={}",
                    scientific(self.initARDRelUnexplainedVariance)
                ),
                format!("--num_gc_bins={}", self.numGCBins),
                format!(
                    "--gc_curve_sd={}",
                    scientific(self.gcCurveStandardDeviation)
                ),
                format!(
                    "--active_class_padding_hybrid_mode={}",
                    self.activeClassPaddingHybridMode
                ),
                format!(
                    "--enable_bias_factors={}",
                    if self.enableBiasFactors {
                        "True"
                    } else {
                        "False"
                    }
                ),
                "--disable_bias_factors_in_active_class=False".into(),
            ]);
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
        for (value,option,label) in [
            (self.maxBiasFactors as f64,MAX_BIAS_FACTORS_LONG_NAME,"Maximum number of bias factors"),
            (self.mappingErrorRate,MAPPING_ERROR_RATE_LONG_NAME,"Mapping error rate"),
            (self.intervalPsiScale,INTERVAL_PSI_SCALE_LONG_NAME,"Typical scale of interval-specific unexplained variance"),
            (self.samplePsiScale,SAMPLE_PSI_SCALE_LONG_NAME,"Typical scale of sample-specific correction to the unexplained variance"),
            (self.depthCorrectionTau,DEPTH_CORRECTION_TAU_LONG_NAME,"Precision of read depth pinning to its global value"),
            (self.logMeanBiasStandardDeviation,LOG_MEAN_BIAS_STANDARD_DEVIATION_LONG_NAME,"Standard deviation of log mean bias"),
            (self.initARDRelUnexplainedVariance,INIT_ARD_REL_UNEXPLAINED_VARIANCE_LONG_NAME,"Initial value of ARD prior precision relative to the scale of interval-specific unexplained variance"),
            (self.gcCurveStandardDeviation,GC_CURVE_STANDARD_DEVIATION_LONG_NAME,"Prior standard deviation of the GC curve from flat"),
        ] {if !(value>0.){return Err(illegalArgument(format!("{label} ({option}) must be positive.")));}}
        if self.activeClassPaddingHybridMode < 0 {
            return Err(illegalArgument(format!("CNV-active interval padding in HYBRID copy-number posterior expectation mode ({ACTIVE_CLASS_PADDING_HYBRID_MODE_LONG_NAME}) must be non-negative.")));
        }
        Ok(())
    }
}

//! Argument changes performed after sample selection. Caller-specific
//! resources (contamination input and genotyper construction) are opened
//! at the same points as in HaplotypeCallerEngine.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    homo_sapiens_constants::DEFAULT_PLOIDY,
    output_mode::OutputMode,
    quality_utils::MIN_USABLE_Q_SCORE,
    reference_confidence_mode::ReferenceConfidenceMode,
};
use std::collections::HashMap;

pub struct InitializationArguments {
    pub samplePloidy: i32,
    pub standardConfidenceForCalling: f64,
    pub annotateAllSitesWithPLs: bool,
    pub doNotRunPhysicalPhasing: bool,
    pub dontGenotype: bool,
    pub emitReferenceConfidence: ReferenceConfidenceMode,
    pub floorBlocks: bool,
    pub baseQualityScoreThreshold: i8,
}
impl InitializationArguments {
    pub fn emitReferenceConfidence(&self) -> bool {
        self.emitReferenceConfidence != ReferenceConfidenceMode::NONE
    }

    /// Pass the caller's optional contamination-file loader. A failed load
    /// must preempt the quality, sample-count and block checks below.
    pub fn validateAndInitializeArgs(
        &mut self,
        sampleCount: usize,
        loadContaminationFile: Option<impl FnOnce() -> HtsResult<()>>,
        mut info: impl FnMut(&str),
    ) -> HtsResult<()> {
        if self.samplePloidy != DEFAULT_PLOIDY && !self.doNotRunPhysicalPhasing {
            self.doNotRunPhysicalPhasing = true;
            info("Currently, physical phasing is only available for diploid samples.");
        }
        if self.dontGenotype && self.emitReferenceConfidence() {
            return Err(Failure(
                2,
                "You cannot request gVCF output and 'do not genotype' at the same time".into(),
            ));
        }
        if self.emitReferenceConfidence() {
            self.standardConfidenceForCalling = -0.0;
            info("Standard Emitting and Calling confidence set to -0.0 for reference-model confidence output");
            if !self.annotateAllSitesWithPLs {
                info("All sites annotated with PLs forced to true for reference-model confidence output");
            }
            self.annotateAllSitesWithPLs = true;
        } else if !self.doNotRunPhysicalPhasing {
            self.doNotRunPhysicalPhasing = true;
            info("Disabling physical phasing, which is supported only for reference-model confidence output");
        }
        if let Some(load) = loadContaminationFile {
            load()?;
        }
        if self.baseQualityScoreThreshold < MIN_USABLE_Q_SCORE {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: BASE_QUALITY_SCORE_THRESHOLD must be greater than or equal to {MIN_USABLE_Q_SCORE} (QualityUtils.MIN_USABLE_Q_SCORE)")));
        }
        if self.emitReferenceConfidence() && sampleCount != 1 {
            return Err(Failure(1,concat!(
                 "Argument emit-ref-confidence has a bad value: Can only be used in single sample mode currently. ",
                 "Use the --sample-name argument to run on a single sample out of a multi-sample BAM file."
            ).into()));
        }
        if self.floorBlocks && !self.emitReferenceConfidence() {
            return Err(Failure(2,"floor-blocks refers to GVCF blocks, so reference confidence mode (emit-ref-confidence) must be specified.".into()));
        }
        Ok(())
    }

    /// The factory retains other caller settings, including allele priors
    /// and any per-sample contamination map. Only discovery settings differ.
    pub fn initializeActiveRegionEvaluationGenotyperEngine<T>(
        &self,
        ploidyRegions: &super::PloidyRegions,
        mut factory: impl FnMut(ActiveRegionArguments) -> HtsResult<T>,
    ) -> HtsResult<ActiveGenotypers<T>> {
        const MAXMIN_CONFIDENCE_FOR_CONSIDERING_A_SITE_AS_POSSIBLE_VARIANT_IN_ACTIVE_REGION_DISCOVERY:f64=4.0;
        const MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY: i32 = 2;
        // Java Math.min propagates NaN. Preserve -0.0 for reference mode.
        let max =
            MAXMIN_CONFIDENCE_FOR_CONSIDERING_A_SITE_AS_POSSIBLE_VARIANT_IN_ACTIVE_REGION_DISCOVERY;
        let confidence = if self.standardConfidenceForCalling > max {
            max
        } else {
            self.standardConfidenceForCalling
        };
        let make = |ploidy: i32| ActiveRegionArguments {
            samplePloidy: ploidy.max(MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY),
            standardConfidenceForCalling: confidence,
            annotateAllSitesWithPLs: self.annotateAllSitesWithPLs,
            outputMode: OutputMode::EMIT_VARIANTS_ONLY,
            CONTAMINATION_FRACTION: 0.0,
            CONTAMINATION_FRACTION_FILE: None,
        };
        let defaultActiveRegionEvaluationGenotyperEngine = factory(make(self.samplePloidy))?;
        let mut ploidyToActiveEvaluationGenotyper =
            HashMap::with_capacity(ploidyRegions.allCustomPloidies().len());
        for &ploidy in ploidyRegions.allCustomPloidies() {
            // Do not coalesce haploid and diploid engines. They use the same
            // discovery ploidy, but the lookup key is the requested ploidy.
            ploidyToActiveEvaluationGenotyper.insert(ploidy, factory(make(ploidy))?);
        }
        Ok(ActiveGenotypers {
            defaultActiveRegionEvaluationGenotyperEngine,
            ploidyToActiveEvaluationGenotyper,
        })
    }
}

pub struct ActiveRegionArguments {
    pub samplePloidy: i32,
    pub standardConfidenceForCalling: f64,
    pub annotateAllSitesWithPLs: bool,
    pub outputMode: OutputMode,
    pub CONTAMINATION_FRACTION: f64,
    pub CONTAMINATION_FRACTION_FILE: Option<std::path::PathBuf>,
}

pub struct ActiveGenotypers<T> {
    pub defaultActiveRegionEvaluationGenotyperEngine: T,
    pub ploidyToActiveEvaluationGenotyper: HashMap<i32, T>,
}

impl InitializationArguments {
    /// HC's local file path. Select samples before loading contamination
    /// fractions, then enforce the remaining reference-mode checks.
    pub fn validateAndInitializeArgsWithContamination(
        &mut self,
        sampleSet: &[&str],
        contaminationFraction: f64,
        file: Option<&std::path::Path>,
        info: impl Fn(&str),
    ) -> HtsResult<crate::standard_caller_argument_collection_native::SampleContamination> {
        use crate::{
            allele_biased_downsampling_utils_native::loadContaminationFile,
            standard_caller_argument_collection_native::SampleContamination,
        };
        let mut contamination = None;
        self.validateAndInitializeArgs(
            sampleSet.len(),
            file.map(|path| {
                || {
                    contamination = Some(loadContaminationFile(
                        path,
                        contaminationFraction,
                        Some(sampleSet),
                        &info,
                    )?);
                    Ok(())
                }
            }),
            &info,
        )?;
        Ok(contamination.unwrap_or_else(|| SampleContamination::new(contaminationFraction)))
    }
}

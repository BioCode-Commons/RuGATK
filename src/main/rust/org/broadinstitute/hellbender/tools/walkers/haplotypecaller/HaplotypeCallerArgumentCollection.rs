//! Typed arguments already used by the Rust engine and header APIs.
//! This is a subset of the CLI argument collection.
#![allow(non_snake_case)]
use crate::{
    genotype_assignment_method::GenotypeAssignmentMethod,
    output_mode::OutputMode,
    reference_confidence_mode::ReferenceConfidenceMode,
};

/// The writer receives the final flags, e.g. after physical phasing is
/// disabled for non-diploid samples. The sample set is already selected.
pub struct HeaderArguments {
    pub annotateDiscovered: bool,
    pub supportVariants: bool,
    pub doNotRunPhysicalPhasing: bool,
    pub flowAssemblyCollapseHKerSize: i32,
    pub filterAlleles: bool,
    pub emitReferenceConfidence: bool,
    pub dragstrParams: bool,
    pub genotypeAssignmentMethod: GenotypeAssignmentMethod,
}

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
}

pub struct ActiveRegionArguments {
    pub samplePloidy: i32,
    pub standardConfidenceForCalling: f64,
    pub annotateAllSitesWithPLs: bool,
    pub outputMode: OutputMode,
    pub CONTAMINATION_FRACTION: f64,
    pub CONTAMINATION_FRACTION_FILE: Option<std::path::PathBuf>,
}

//! HaplotypeCaller settings used by ordinary assembly and reference output.
#![allow(non_snake_case)]

use crate::{
    haplotype_caller_engine::{GenotypingReadArguments, DEFAULT_READ_QUALITY_FILTER_THRESHOLD},
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    reference_types::HtsResult,
    standard_caller_argument_collection::StandardCallerArgumentCollection,
};

pub const GQ_BAND_LONG_NAME: &str = "gvcf-gq-bands";
pub const GQ_BAND_SHORT_NAME: &str = "GQB";
pub const OUTPUT_BLOCK_LOWER_BOUNDS: &str = "floor-blocks";

pub struct HaplotypeCallerArgumentCollection<'a> {
    pub standardArgs: StandardCallerArgumentCollection<'a>,
    pub assemblyArgs: AssemblyBasedCallerArgumentCollection<'a>,
    pub GVCFGQBands: Vec<i32>,
    pub sampleNameToUse: Option<String>,
    pub floorBlocks: bool,
    pub indelSizeToEliminateInRefModel: i32,
    pub activeRegionAltMultiplier: f64,
    pub doNotRunPhysicalPhasing: bool,
    pub mappingQualityThreshold: i32,
    pub keepRG: Option<String>,
    pub dontGenotype: bool,
    pub useFilteredReadMapForAnnotations: bool,
    pub disableSpanningEventGenotyping: bool,
    pub disableOptimizations: bool,
    pub justDetermineActiveRegions: bool,
    pub doNotCorrectOverlappingBaseQualities: bool,
}
impl HaplotypeCallerArgumentCollection<'_> {
    pub fn new(env: &mut jni::JNIEnv) -> HtsResult<Self> {
        Ok(Self {
            standardArgs: StandardCallerArgumentCollection::default(),
            assemblyArgs: AssemblyBasedCallerArgumentCollection::new(env)?,
            GVCFGQBands: (1..=60).chain([70, 80, 90, 99]).collect(),
            sampleNameToUse: None,
            floorBlocks: false,
            indelSizeToEliminateInRefModel: 10,
            activeRegionAltMultiplier: 1.0,
            doNotRunPhysicalPhasing: false,
            mappingQualityThreshold: DEFAULT_READ_QUALITY_FILTER_THRESHOLD,
            keepRG: None,
            dontGenotype: false,
            useFilteredReadMapForAnnotations: false,
            disableSpanningEventGenotyping: false,
            disableOptimizations: false,
            justDetermineActiveRegions: false,
            doNotCorrectOverlappingBaseQualities: false,
        })
    }

    pub fn genotypingReadArguments(&self) -> GenotypingReadArguments<'_> {
        GenotypingReadArguments {
            mappingQualityThreshold: self.mappingQualityThreshold,
            keepRG: self.keepRG.as_deref(),
            dontGenotype: self.dontGenotype,
        }
    }
}

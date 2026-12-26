//! Argument names and defaults for GATK 4.7 pileup detection. CLI parsing and
//! validation belong to the parent caller's argument collection.
#![allow(non_snake_case)]

pub const PILEUP_DETECTION_LONG_NAME: &str = "pileup-detection";
pub const PILEUP_DETECTION_ENABLE_INDELS: &str = "pileup-detection-enable-indel-pileup-calling";
pub const PILEUP_DETECTION_SNP_THRESHOLD: &str = "pileup-detection-snp-alt-threshold";
pub const PILEUP_DETECTION_ABSOLUTE_ALT_DEPTH: &str = "pileup-detection-absolute-alt-depth";
pub const PILEUP_DETECTION_INDEL_THRESHOLD: &str = "pileup-detection-indel-alt-threshold";
pub const PILEUP_DETECTION_FILTER_COVERAGE_LONG_NAME: &str =
    "pileup-detection-filter-coverage-threshold";
pub const PILEUP_DETECTION_SNP_BASEQUALITY_THRESHOLD: &str =
    "pileup-detection-snp-basequality-filter";
pub const PILEUP_DETECTION_ACTIVE_REGION_PHRED_THRESHOLD_LONG_NAME: &str =
    "pileup-detection-active-region-phred-threshold";
pub const PILEUP_DETECTION_BAD_READ_RATIO_LONG_NAME: &str = "pileup-detection-bad-read-tolerance";
pub const PILEUP_DETECTION_PROPER_PAIR_READ_BADNESS_LONG_NAME: &str =
    "pileup-detection-proper-pair-read-badness";
pub const PILEUP_DETECTION_EDIT_DISTANCE_BADNESS_LONG_NAME: &str =
    "pileup-detection-edit-distance-read-badness-threshold";
pub const PILEUP_DETECTION_CHIMERIC_READ_BADNESS_LONG_NAME: &str =
    "pileup-detection-chimeric-read-badness";
pub const PILEUP_DETECTION_TLEN_MEAN_LONG_NAME: &str =
    "pileup-detection-template-mean-badness-threshold";
pub const PILEUP_DETECTION_TLEN_STD_LONG_NAME: &str =
    "pileup-detection-template-std-badness-threshold";
pub const PILEUP_DETECTION_INDEL_SNP_BLOCKING_RANGE: &str =
    "pileup-detection-snp-adjacent-to-assembled-indel-range";
pub const PILEUP_DETECTION_FILTER_ASSEMBLY_HAPS_THRESHOLD: &str =
    "pileup-detection-filter-assembly-alt-bad-read-tolerance";
pub const PILEUP_DETECTION_EDIT_DISTANCE_BADNESS_FOR_ASSEMBLY_LONG_NAME: &str =
    "pileup-detection-edit-distance-read-badness-for-assembly-filtering-threshold";
pub const GENERATE_PARTIALLY_DETERMINED_HAPLOTYPES_LONG_NAME: &str = "use-pdhmm";
pub const DETERMINE_PD_HAPS: &str = "make-determined-haps-from-pd-code";
pub const DEBUG_PILEUPCALLING_ARG: &str = "print-pileupcalling-status";
pub const FALLBACK_TO_ALT_HAP_CONSTRUCITON_IF_ABORTED: &str = "fallback-gga-if-pdhmm-fails";
pub const PDHMM_READ_OVERLAP_OPTIMIZATION: &str = "use-pdhmm-overlap-optimization";
pub const PDHMM_DEBUG_OUTPUT: &str = "pdhmm-results-file";

#[derive(Clone, Debug, PartialEq)]
pub struct PileupDetectionArgumentCollection {
    pub usePileupDetection: bool,
    pub generatePDHaplotypes: bool,
    pub pdhmmOptimization: bool,
    pub pdhmmDebugOutputResults: Option<std::path::PathBuf>,
    pub useDeterminedHaplotypesDespitePdhmmMode: bool,
    pub debugPileupStdout: bool,
    pub useGGAFallback: bool,
    pub detectIndels: bool,
    pub activeRegionPhredThreshold: f64,
    pub numHaplotypesToIterate: i32,
    pub filteringKmerSize: i32,
    pub snpThreshold: f64,
    pub indelThreshold: f64,
    pub pileupAbsoluteDepth: f64,
    pub snpAdjacentToAssemblyIndel: i32,
    pub qualityForSnpsInPileupDetection: i32,
    pub badReadThreshold: f64,
    pub badReadProperPair: bool,
    pub badReadEditDistance: f64,
    pub badReadSecondaryOrSupplementary: bool,
    pub templateLengthMean: f64,
    pub templateLengthStd: f64,
    pub assemblyBadReadThreshold: f64,
    pub assemblyBadReadEditDistance: f64,
}

impl Default for PileupDetectionArgumentCollection {
    fn default() -> Self {
        Self {
            usePileupDetection: false,
            generatePDHaplotypes: false,
            pdhmmOptimization: false,
            pdhmmDebugOutputResults: None,
            useDeterminedHaplotypesDespitePdhmmMode: false,
            debugPileupStdout: false,
            useGGAFallback: true,
            detectIndels: false,
            activeRegionPhredThreshold: 0.0,
            numHaplotypesToIterate: 5,
            filteringKmerSize: 10,
            snpThreshold: 0.1,
            indelThreshold: 0.1,
            pileupAbsoluteDepth: 0.0,
            snpAdjacentToAssemblyIndel: 5,
            qualityForSnpsInPileupDetection: 12,
            badReadThreshold: 0.0,
            badReadProperPair: true,
            badReadEditDistance: 0.08,
            badReadSecondaryOrSupplementary: true,
            templateLengthMean: 0.0,
            templateLengthStd: 0.0,
            assemblyBadReadThreshold: 0.0,
            assemblyBadReadEditDistance: 0.12,
        }
    }
}

//! Mutect2-specific options and derived thresholds. Input paths are retained
//! as supplied until the feature or read source is opened.
#![allow(non_snake_case, non_camel_case_types)]
use crate::reference_confidence_mode::ReferenceConfidenceMode;
use std::path::PathBuf;
pub const TUMOR_SAMPLE_LONG_NAME: &str = "tumor-sample";
pub const TUMOR_SAMPLE_SHORT_NAME: &str = "tumor";
pub const NORMAL_SAMPLE_LONG_NAME: &str = "normal-sample";
pub const NORMAL_SAMPLE_SHORT_NAME: &str = "normal";
pub const PANEL_OF_NORMALS_LONG_NAME: &str = "panel-of-normals";
pub const PANEL_OF_NORMALS_SHORT_NAME: &str = "pon";
pub const GENOTYPE_PON_SITES_LONG_NAME: &str = "genotype-pon-sites";
pub const GENOTYPE_GERMLINE_SITES_LONG_NAME: &str = "genotype-germline-sites";
pub const GENOTYPE_GERMLINE_SITES_FRACTION_LONG_NAME: &str = "genotype-germline-sites-fraction";
pub const GERMLINE_RESOURCE_LONG_NAME: &str = "germline-resource";
pub const DEFAULT_AF_LONG_NAME: &str = "af-of-alleles-not-in-resource";
pub const DEFAULT_AF_SHORT_NAME: &str = "default-af";
pub const EMISSION_LOD_LONG_NAME: &str = "tumor-lod-to-emit";
pub const EMISSION_LOG_SHORT_NAME: &str = "emit-lod";
pub const INITIAL_TUMOR_LOG_10_ODDS_LONG_NAME: &str = "initial-tumor-lod";
pub const INITIAL_TUMOR_LOG_10_ODDS_SHORT_NAME: &str = "init-lod";
pub const MAX_POPULATION_AF_LONG_NAME: &str = "max-population-af";
pub const MAX_POPULATION_AF_SHORT_NAME: &str = "max-af";
pub const DOWNSAMPLING_STRIDE_LONG_NAME: &str = "downsampling-stride";
pub const DOWNSAMPLING_STRIDE_SHORT_NAME: &str = "stride";
pub const MAX_SUSPICIOUS_READS_PER_ALIGNMENT_START_LONG_NAME: &str =
    "max-suspicious-reads-per-alignment-start";
pub const NORMAL_LOG_10_ODDS_LONG_NAME: &str = "normal-lod";
pub const IGNORE_ITR_ARTIFACTS_LONG_NAME: &str = "ignore-itr-artifacts";
pub const MITOCHONDRIA_MODE_LONG_NAME: &str = "mitochondria-mode";
pub const MICROBIAL_MODE_LONG_NAME: &str = "microbial-mode";
pub const CALLABLE_DEPTH_LONG_NAME: &str = "callable-depth";
pub const PCR_SNV_QUAL_LONG_NAME: &str = "pcr-snv-qual";
pub const PCR_INDEL_QUAL_LONG_NAME: &str = "pcr-indel-qual";
pub const MULTIPLE_SUBSTITUTION_BASE_QUAL_CORRECTION: &str = "base-qual-correction-factor";
pub const F1R2_TAR_GZ_NAME: &str = "f1r2-tar-gz";
pub const DEFAULT_AF_FOR_TUMOR_ONLY_CALLING: f64 = 5e-8;
pub const DEFAULT_AF_FOR_TUMOR_NORMAL_CALLING: f64 = 1e-6;
pub const DEFAULT_AF_FOR_MITO_CALLING: f64 = 4e-3;
pub const DEFAULT_EMISSION_LOG_10_ODDS: f64 = 3.0;
pub const DEFAULT_MITO_EMISSION_LOD: f64 = 0.;
pub const DEFAULT_INITIAL_LOG_10_ODDS: f64 = 2.0;
pub const DEFAULT_NORMAL_LOG_10_ODDS: f64 = 2.2;
pub const DEFAULT_MITO_INITIAL_LOG_10_ODDS: f64 = 0.;
pub const DEFAULT_GVCF_LOG_10_ODDS: f64 = f64::NEG_INFINITY;
pub const DEFAULT_CALLABLE_DEPTH: i32 = 10;
pub const DEFAULT_MITO_PRUNING_LOG_ODDS_THRESHOLD: f64 = -4. * std::f64::consts::LN_10;
pub const INDEPENDENT_MATES_LONG_NAME: &str = "independent-mates";
pub const MINIMUM_ALLELE_FRACTION_LONG_NAME: &str = "minimum-allele-fraction";
pub const MINIMUM_ALLELE_FRACTION_SHORT_NAME: &str = "min-AF";
pub const LOD_BAND_LONG_NAME: &str = "gvcf-lod-band";
pub const LOD_BAND_SHORT_NAME: &str = "LODB";
pub const FLOW_M2_MODE_LONG_NAME: &str = "flow-mode";
pub const PERMUTECT_TRAINING_NON_ARTIFACT_RATIO: &str = "permutect-non-artifact-ratio";
pub const PERMUTECT_REF_DOWNSAMPLE_LONG_NAME: &str = "permutect-ref-downsample";
pub const PERMUTECT_ALT_DOWNSAMPLE_LONG_NAME: &str = "permutect-alt-downsample";
pub const PERMUTECT_TRAINING_DATASET_LONG_NAME: &str = "permutect-training-dataset";
pub const PERMUTECT_TEST_DATASET_LONG_NAME: &str = "permutect-test-dataset";
pub const PERMUTECT_TRAINING_TRUTH_LONG_NAME: &str = "permutect-training-truth";
pub const PERMUTECT_TEST_TRUTH_LONG_NAME: &str = "permutect-test-truth";
pub const PERMUTECT_DATASET_MODE_LONG_NAME: &str = "permutect-dataset-mode";
pub const DEFAULT_PERMUTECT_REF_DOWNSAMPLE: i32 = 10;
pub const DEFAULT_PERMUTECT_ALT_DOWNSAMPLE: i32 = 20;
pub const DEFAULT_PERMUTECT_NON_ARTIFACT_RATIO: i32 = 1;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PermutectDatasetMode {
    ILLUMINA,
    ULTIMA,
}
impl PermutectDatasetMode {
    pub fn getNumReadFeatures(self) -> i32 {
        // Nine basic features and five at each of the ranges 5, 10, 20.
        9 + 5 * 3
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FlowMode {
    NONE,
    STANDARD,
    ADVANCED,
}
impl FlowMode {
    pub fn getNameValuePairs(self) -> Vec<&'static str> {
        let mut pairs = Vec::new();
        if self == Self::ADVANCED {
            pairs.extend([
                "pruning-lod-threshold",
                "3.0",
                "enable-dynamic-read-disqualification-for-genotyping",
                "true",
                "dynamic-read-disqualification-threshold",
                "10",
                "minimum-mapping-quality",
                "1",
            ]);
        }
        // Child settings precede their parent's defaults.
        if self != Self::NONE {
            pairs.extend([
                "mbq",
                "0",
                "flow-filter-alleles",
                "true",
                "flow-filter-alleles-sor-threshold",
                "3",
                "flow-assembly-collapse-hmer-size",
                "-1",
                "override-fragment-softclip-check",
                "true",
                "flow-likelihood-parallel-threads",
                "2",
                "flow-likelihood-optimized-comp",
                "true",
                "likelihood-calculation-engine",
                "FlowBased",
            ]);
        }
        pairs
    }
}

#[derive(Clone, Debug)]
pub struct M2ArgumentCollection {
    pub f1r2TarGz: Option<PathBuf>,
    pub tumorSample: Option<String>,
    pub normalSamples: Vec<String>,
    pub pon: Option<String>,
    pub genotypePonSites: bool,
    pub genotypeGermlineSites: bool,
    pub genotypeGermlineSitesFraction: f64,
    pub germlineResource: Option<String>,
    pub afOfAllelesNotInGermlineResource: f64,
    pub mitochondria: bool,
    /// Resolved after command-line validation. None denotes the standard set.
    pub somaticAnnotations: Option<Vec<&'static str>>,
    pub maxPermutectRefCount: i32,
    pub maxPermutectAltCount: i32,
    pub permutectNonArtifactRatio: i32,
    pub permutectTestDataset: Option<PathBuf>,
    pub permutectTrainingDataset: Option<PathBuf>,
    pub permutectDatasetMode: PermutectDatasetMode,
    pub permutectTrainingTruth: Option<String>,
    pub permutectTestTruth: Option<String>,
    pub emissionLog10Odds: f64,
    pub initialLog10Odds: f64,
    pub pcrSnvQual: i32,
    pub pcrIndelQual: i32,
    pub activeRegionMultipleSubstitutionBaseQualCorrection: i32,
    pub maxPopulationAlleleFrequency: f64,
    pub downsamplingStride: i32,
    pub callableDepth: i32,
    pub maxSuspiciousReadsPerAlignmentStart: i32,
    pub normalLog10Odds: f64,
    pub dontClipITRArtifacts: bool,
    pub GVCFGQBands: Vec<f64>,
    pub minAF: f64,
    pub independentMates: bool,
    pub flowMode: FlowMode,
    pub emitReferenceConfidence: ReferenceConfidenceMode,
}

impl Default for M2ArgumentCollection {
    fn default() -> Self {
        Self {
            f1r2TarGz: None,
            tumorSample: None,
            normalSamples: Vec::new(),
            pon: None,
            genotypePonSites: false,
            genotypeGermlineSites: false,
            genotypeGermlineSitesFraction: 1.,
            germlineResource: None,
            afOfAllelesNotInGermlineResource: -1.,
            mitochondria: false,
            somaticAnnotations: None,
            maxPermutectRefCount: DEFAULT_PERMUTECT_REF_DOWNSAMPLE,
            maxPermutectAltCount: DEFAULT_PERMUTECT_ALT_DOWNSAMPLE,
            permutectNonArtifactRatio: DEFAULT_PERMUTECT_NON_ARTIFACT_RATIO,
            permutectTestDataset: None,
            permutectTrainingDataset: None,
            permutectDatasetMode: PermutectDatasetMode::ILLUMINA,
            permutectTrainingTruth: None,
            permutectTestTruth: None,
            emissionLog10Odds: DEFAULT_EMISSION_LOG_10_ODDS,
            initialLog10Odds: DEFAULT_INITIAL_LOG_10_ODDS,
            pcrSnvQual: 40,
            pcrIndelQual: 40,
            // Math.round(10 * Math.log10(3)).
            activeRegionMultipleSubstitutionBaseQualCorrection: 5,
            maxPopulationAlleleFrequency: 0.01,
            downsamplingStride: 1,
            callableDepth: DEFAULT_CALLABLE_DEPTH,
            maxSuspiciousReadsPerAlignmentStart: 0,
            normalLog10Odds: DEFAULT_NORMAL_LOG_10_ODDS,
            dontClipITRArtifacts: false,
            GVCFGQBands: (-5..=2).map(|x| f64::from(x) * 0.5).collect(),
            minAF: 0.,
            independentMates: false,
            flowMode: FlowMode::NONE,
            emitReferenceConfidence: ReferenceConfidenceMode::NONE,
        }
    }
}

impl M2ArgumentCollection {
    pub(crate) fn usesAnnotation(&self, name: &str) -> bool {
        self.somaticAnnotations.as_ref().map_or_else(
            || name != "OriginalAlignment" || self.mitochondria,
            |selected| selected.contains(&name),
        )
    }
    pub fn getDefaultMaxMnpDistance(&self) -> i32 {
        1
    }
    /// Mitochondrial overrides are supplied by the command-line parser, not
    /// selected again here. An explicitly specified zero remains zero.
    pub fn getDefaultAlleleFrequency(&self) -> f64 {
        if self.afOfAllelesNotInGermlineResource >= 0. {
            self.afOfAllelesNotInGermlineResource
        } else if self.normalSamples.is_empty() {
            DEFAULT_AF_FOR_TUMOR_ONLY_CALLING
        } else {
            DEFAULT_AF_FOR_TUMOR_NORMAL_CALLING
        }
    }
    pub fn getMitochondriaModeNameValuePairs(&self) -> Vec<String> {
        use rupicard_jdk::java::lang::double::toString;
        vec![
            DEFAULT_AF_LONG_NAME.into(),
            toString(DEFAULT_AF_FOR_MITO_CALLING),
            EMISSION_LOD_LONG_NAME.into(),
            toString(DEFAULT_MITO_EMISSION_LOD),
            INITIAL_TUMOR_LOG_10_ODDS_LONG_NAME.into(),
            toString(DEFAULT_MITO_INITIAL_LOG_10_ODDS),
            "recover-all-dangling-branches".into(),
            "true".into(),
            "pruning-lod-threshold".into(),
            toString(DEFAULT_MITO_PRUNING_LOG_ODDS_THRESHOLD),
            "annotation".into(),
            "OriginalAlignment".into(),
        ]
    }
    pub fn getEmissionLogOdds(&self) -> f64 {
        let x = if self.emitReferenceConfidence != ReferenceConfidenceMode::NONE {
            DEFAULT_GVCF_LOG_10_ODDS
        } else {
            self.emissionLog10Odds
        };
        x * std::f64::consts::LN_10
    }
    pub fn getInitialLogOdds(&self) -> f64 {
        let x = if self.emitReferenceConfidence != ReferenceConfidenceMode::NONE {
            DEFAULT_GVCF_LOG_10_ODDS
        } else {
            self.initialLog10Odds
        };
        x * std::f64::consts::LN_10
    }
}

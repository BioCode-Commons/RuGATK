//! GenotypeCalculationArgumentCollection in GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    feature_input::FeatureInput,
    genotype_assignment_method::GenotypeAssignmentMethod,
    homo_sapiens_constants::{DEFAULT_PLOIDY, INDEL_HETEROZYGOSITY, SNP_HETEROZYGOSITY},
};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;

pub const SUPPORTING_CALLSET_LONG_NAME: &str = "population-callset";
pub const SUPPORTING_CALLSET_SHORT_NAME: &str = "population";
pub const NUM_REF_SAMPLES_LONG_NAME: &str = "num-reference-samples-if-no-call";
pub const CALL_CONFIDENCE_LONG_NAME: &str = "standard-min-confidence-threshold-for-calling";
pub const CALL_CONFIDENCE_SHORT_NAME: &str = "stand-call-conf";
pub const MAX_ALTERNATE_ALLELES_LONG_NAME: &str = "max-alternate-alleles";
pub const MAX_GENOTYPE_COUNT_LONG_NAME: &str = "max-genotype-count";
pub const SAMPLE_PLOIDY_SHORT_NAME: &str = "ploidy";
pub const SAMPLE_PLOIDY_LONG_NAME: &str = "sample-ploidy";
pub const GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME: &str = "genotype-assignment-method";
pub const USE_POSTERIORS_TO_CALCULATE_QUAL_LONG_NAME: &str = "use-posteriors-to-calculate-qual";
pub const DEFAULT_STANDARD_CONFIDENCE_FOR_CALLING: f64 = 30.0;
pub const DEFAULT_MAX_ALTERNATE_ALLELES: i32 = 6;
pub const DEFAULT_MAX_GENOTYPE_COUNT: i32 = 1024;

/// Barclay visits these fields in declaration order. Only the feature input accepts a tag.
pub(crate) const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new(USE_POSTERIORS_TO_CALCULATE_QUAL_LONG_NAME, "gp-qual", true, false),
    Spec::new("dont-use-dragstr-priors", "", true, false),
    Spec::new("use-new-qual-calculator", "new-qual", true, false),
    Spec::new("annotate-with-num-discovered-alleles", "", true, false),
    Spec::new("heterozygosity", "", false, false),
    Spec::new("indel-heterozygosity", "", false, false),
    Spec::new("heterozygosity-stdev", "", false, false),
    Spec::new(CALL_CONFIDENCE_LONG_NAME, CALL_CONFIDENCE_SHORT_NAME, false, false),
    Spec::new(MAX_ALTERNATE_ALLELES_LONG_NAME, "", false, false),
    Spec::new(MAX_GENOTYPE_COUNT_LONG_NAME, "", false, false),
    Spec::new(SAMPLE_PLOIDY_LONG_NAME, SAMPLE_PLOIDY_SHORT_NAME, false, false),
    Spec::new(SUPPORTING_CALLSET_LONG_NAME, SUPPORTING_CALLSET_SHORT_NAME, false, false)
        .taggable(),
    Spec::new(NUM_REF_SAMPLES_LONG_NAME, "", false, false),
    Spec::new(GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME, "gam", false, false),
];

/// The Java clone is shallow: a supporting callset remains the same input.
#[derive(Clone)]
pub struct GenotypeCalculationArgumentCollection<'a> {
    pub usePosteriorProbabilitiesToCalculateQual: bool,
    pub dontUseDragstrPriors: bool,
    pub useNewAFCalculator: bool,
    pub ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED: bool,
    pub snpHeterozygosity: Option<f64>,
    pub indelHeterozygosity: f64,
    pub heterozygosityStandardDeviation: f64,
    pub standardConfidenceForCalling: f64,
    pub maxAlternateAlleles: i32,
    pub maxGenotypeCount: i32,
    pub samplePloidy: i32,
    pub supportVariants: Option<&'a FeatureInput<'a>>,
    pub numRefIfMissing: i32,
    pub genotypeAssignmentMethod: GenotypeAssignmentMethod,
}
impl Default for GenotypeCalculationArgumentCollection<'_> {
    fn default() -> Self {
        Self {
            usePosteriorProbabilitiesToCalculateQual: false,
            dontUseDragstrPriors: false,
            useNewAFCalculator: true,
            ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED: false,
            snpHeterozygosity: Some(SNP_HETEROZYGOSITY),
            indelHeterozygosity: INDEL_HETEROZYGOSITY,
            heterozygosityStandardDeviation: 0.01,
            standardConfidenceForCalling: DEFAULT_STANDARD_CONFIDENCE_FOR_CALLING,
            maxAlternateAlleles: DEFAULT_MAX_ALTERNATE_ALLELES,
            maxGenotypeCount: DEFAULT_MAX_GENOTYPE_COUNT,
            samplePloidy: DEFAULT_PLOIDY,
            supportVariants: None,
            numRefIfMissing: 0,
            genotypeAssignmentMethod: GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN,
        }
    }
}

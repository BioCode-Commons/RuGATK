//! VariantRecalibratorArgumentCollection.Mode for the tranche readers and writer.
#![allow(non_snake_case)]

#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Mode {
    SNP,
    INDEL,
    BOTH,
}

impl Mode {
    // Both callers need the exact Java enum name. Barclay wraps a failed
    // lookup differently from the file reader.
    pub(crate) fn valueOf(name: &str) -> Option<Self> {
        match name {
            "SNP" => Some(Self::SNP),
            "INDEL" => Some(Self::INDEL),
            "BOTH" => Some(Self::BOTH),
            _ => None,
        }
    }

    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::SNP => "SNP",
            Self::INDEL => "INDEL",
            Self::BOTH => "BOTH",
        }
    }
}

/// Settings supplied to the VQSR data manager and model builder.
pub(crate) struct VariantRecalibratorArgumentCollection {
    pub MODE: Mode,
    pub useASannotations: bool,
    pub MAX_GAUSSIANS: i32,
    pub MAX_GAUSSIANS_FOR_NEGATIVE_MODEL: i32,
    pub MAX_ITERATIONS: i32,
    pub NUM_KMEANS_ITERATIONS: i32,
    pub STD_THRESHOLD: f64,
    pub SHRINKAGE: f64,
    pub DIRICHLET_PARAMETER: f64,
    pub PRIOR_COUNTS: f64,
    pub MAX_NUM_TRAINING_DATA: i32,
    pub MIN_NUM_BAD_VARIANTS: i32,
    pub BAD_LOD_CUTOFF: f64,
    pub MQ_CAP: i32,
    pub MQ_JITTER: f64,
    pub debugStdevThresholding: bool,
}

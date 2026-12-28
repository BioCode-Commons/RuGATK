//! Arguments for the BWA realignment step of FilterAlignmentArtifacts.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double::parseDouble, integer::parseInt, j_str::JStr};

pub const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new("bwa-mem-index-image", "index", false, false).required(),
    Spec::new("max-reasonable-fragment-length", "", false, false),
    Spec::new("min-aligner-score-difference-per-base", "", false, false),
    Spec::new("min-mismatch-difference-per-base", "", false, false),
    Spec::new("num-regular-contigs", "", false, false),
    Spec::new("minimum-seed-length", "min-seed-length", false, false),
    Spec::new("drop-ratio", "drop-ratio", false, false),
    Spec::new("seed-split-factor", "split-factor", false, false),
];

pub struct RealignmentArgumentCollection {
    pub bwaMemIndexImage: Option<String>,
    pub maxReasonableFragmentLength: i32,
    pub minAlignerScoreDifferencePerBase: f64,
    pub minMismatchDifferencePerBase: f64,
    pub numRegularContigs: i32,
    pub minSeedLength: i32,
    pub dropRatio: f64,
    pub splitFactor: f64,
}

impl Default for RealignmentArgumentCollection {
    fn default() -> Self {
        Self {
            bwaMemIndexImage: None,
            maxReasonableFragmentLength: Self::DEFAULT_MAX_REASONABLE_FRAGMENT_LENGTH,
            minAlignerScoreDifferencePerBase: Self::DEFAULT_MIN_ALIGNER_SCORE_DIFFERENCE_PER_BASE,
            minMismatchDifferencePerBase: Self::DEFAULT_MIN_MISMATCH_DIFFERENCE_PER_BASE,
            numRegularContigs: Self::DEFAULT_NUM_REGULAR_CONTIGS,
            minSeedLength: Self::DEFAULT_MIN_SEED_LENGTH,
            dropRatio: Self::DEFAULT_DROP_RATIO,
            splitFactor: Self::DEFAULT_SEED_SPLIT_FACTOR,
        }
    }
}

impl RealignmentArgumentCollection {
    pub const DEFAULT_MIN_SEED_LENGTH: i32 = 14;
    pub const DEFAULT_DROP_RATIO: f64 = 0.2;
    pub const DEFAULT_SEED_SPLIT_FACTOR: f64 = 0.5;
    pub const DEFAULT_MAX_REASONABLE_FRAGMENT_LENGTH: i32 = 100000;
    pub const DEFAULT_MIN_ALIGNER_SCORE_DIFFERENCE_PER_BASE: f64 = 0.2;
    pub const DEFAULT_MIN_MISMATCH_DIFFERENCE_PER_BASE: f64 = 0.02;
    pub const DEFAULT_NUM_REGULAR_CONTIGS: i32 = 250000;

    pub fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let mut result = Self {
            bwaMemIndexImage: args.get("bwa-mem-index-image").filter(|s| *s != "null").map(str::to_owned),
            ..Self::default()
        };
        // Preserve declaration order if more than one option is invalid.
        let integer = |name: &str, dest: &mut i32| -> HtsResult<()> {
            if let Some(value) = args.get(name) {
                *dest = parseInt(&JStr::from(value)).map_err(|_| bad(name, value, "Integer"))?;
            }
            Ok(())
        };
        let double = |name: &str, dest: &mut f64| -> HtsResult<()> {
            if let Some(value) = args.get(name) {
                *dest = parseDouble(&JStr::from(value)).map_err(|_| bad(name, value, "Double"))?;
            }
            Ok(())
        };
        integer("max-reasonable-fragment-length", &mut result.maxReasonableFragmentLength)?;
        double("min-aligner-score-difference-per-base", &mut result.minAlignerScoreDifferencePerBase)?;
        double("min-mismatch-difference-per-base", &mut result.minMismatchDifferencePerBase)?;
        integer("num-regular-contigs", &mut result.numRegularContigs)?;
        integer("minimum-seed-length", &mut result.minSeedLength)?;
        double("drop-ratio", &mut result.dropRatio)?;
        double("seed-split-factor", &mut result.splitFactor)?;
        Ok(result)
    }
}

fn bad(name: &str, value: &str, kind: &str) -> Failure {
    Failure(1, format!(
        "Argument {name} has a bad value: {value}. Failure constructing '{kind}' from the string '{value}'."
    ))
}

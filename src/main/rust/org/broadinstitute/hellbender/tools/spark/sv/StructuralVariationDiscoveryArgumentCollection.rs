//! Thresholds and file options consumed by the SV metadata and evidence tools.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

pub(crate) const ARGUMENTS: [Spec<'static>; 11] = [
    // The upstream collection requires these two assembly inputs during
    // parsing. ExtractSVEvidenceSpark itself never opens them.
    Spec::new("aligner-index-image", "", false, false).required(),
    Spec::new("kmers-to-ignore", "", false, false).required(),
    Spec::new("min-evidence-mapq", "", false, false),
    Spec::new("min-evidence-match-length", "", false, false),
    Spec::new("allowed-short-fragment-overhang", "", false, false),
    Spec::new("max-tracked-fragment-length", "", false, false),
    Spec::new("high-depth-coverage-factor", "", false, false),
    Spec::new("high-depth-coverage-peak-factor", "", false, false),
    Spec::new("read-metadata", "", false, false),
    Spec::new("high-coverage-intervals", "", false, false),
    Spec::new("cross-contigs-to-ignore", "", false, false),
];

pub(crate) struct FindBreakpointEvidenceSparkArgumentCollection {
    pub(crate) minEvidenceMapQ: i32,
    pub(crate) minEvidenceMatchLength: i32,
    pub(crate) allowedShortFragmentOverhang: i32,
    pub(crate) maxTrackedFragmentLength: i32,
    pub(crate) highDepthCoverageFactor: i32,
    pub(crate) highDepthCoveragePeakFactor: i32,
}
impl Default for FindBreakpointEvidenceSparkArgumentCollection {
    fn default() -> Self {
        Self {
            minEvidenceMapQ: 20,
            minEvidenceMatchLength: 45,
            allowedShortFragmentOverhang: 10,
            maxTrackedFragmentLength: 2000,
            highDepthCoverageFactor: 3,
            highDepthCoveragePeakFactor: 7,
        }
    }
}
impl FindBreakpointEvidenceSparkArgumentCollection {
    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        let mut p = Self::default();
        for (name, dest) in [
            ("min-evidence-mapq", &mut p.minEvidenceMapQ),
            ("min-evidence-match-length", &mut p.minEvidenceMatchLength),
            (
                "allowed-short-fragment-overhang",
                &mut p.allowedShortFragmentOverhang,
            ),
            (
                "max-tracked-fragment-length",
                &mut p.maxTrackedFragmentLength,
            ),
            (
                "high-depth-coverage-peak-factor",
                &mut p.highDepthCoveragePeakFactor,
            ),
            ("high-depth-coverage-factor", &mut p.highDepthCoverageFactor),
        ] {
            if let Some(raw) = args.get(name) {
                *dest=parseInt(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))?;
            }
        }
        Ok(p)
    }
}

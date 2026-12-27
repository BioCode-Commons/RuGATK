//! GATK 4.7 FlowFeatureMapper argument declarations.
#![allow(non_snake_case)]
use super::CopyAttrInfo;
use crate::{
    failure::{Failure, HtsResult},
    flow_based_argument_collection_native::{doubleArg, integerArg},
    queryname_sam::exception,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub(super) struct FlowFeatureMapperArgumentCollection {
    pub limitScore: f64,
    pub copyAttr: Vec<CopyAttrInfo>,
    pub snvIdenticalBases: usize,
    pub snvIdenticalBasesAfter: usize,
    pub maxScore: f64,
    pub minScore: f64,
    pub excludeNaNScores: bool,
    pub includeDupReads: bool,
    pub keepNegatives: bool,
    pub keepSupplementaryAlignments: bool,
    pub surroundingMediaQualitySize: Option<i32>,
    pub surroundingMeanQualitySize: Option<i32>,
    pub reportAllAlts: bool,
    pub tagBasesWithAdjacentRefDiff: bool,
}
impl FlowFeatureMapperArgumentCollection {
    pub const ARGUMENTS: &'static [(Spec<'static>, Option<&'static str>)] = &[
        (Spec::new("mapping-feature", "", false, false), Some("SNV")),
        (Spec::new("limit-score", "", false, false), Some("NaN")),
        (Spec::new("copy-attr", "", false, true), None),
        (Spec::new("copy-attr-prefix", "", false, false), Some("")),
        (
            Spec::new("snv-identical-bases", "", false, false),
            Some("1"),
        ),
        (
            Spec::new("snv-identical-bases-after", "", false, false),
            Some("0"),
        ),
        (Spec::new("max-score", "", false, false), Some("Infinity")),
        (Spec::new("min-score", "", false, false), Some("-Infinity")),
        (
            Spec::new("exclude-nan-scores", "", true, false),
            Some("false"),
        ),
        (
            Spec::new("include-dup-reads", "", true, false),
            Some("false"),
        ),
        (Spec::new("keep-negatives", "", true, false), Some("false")),
        (
            Spec::new("keep-supplementary-alignments", "", true, false),
            Some("false"),
        ),
        (Spec::new("debug-negatives", "", true, false), Some("false")),
        (Spec::new("debug-read-name", "", false, true), None),
        (
            Spec::new("surrounding-median-quality-size", "", false, false),
            None,
        ),
        (
            Spec::new("surrounding-mean-quality-size", "", false, false),
            None,
        ),
        (Spec::new("report-all-alts", "", true, false), Some("false")),
        (
            Spec::new("tag-bases-with-adjacent-ref-diff", "", true, false),
            Some("false"),
        ),
    ];
    pub fn parse(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let flag = |name| args.get(name) == Some("true");
        let number = |name| {
            args.get(name)
                .map(|_| integerArg(args, name, 0))
                .transpose()
        };
        let span = |name, default| {
            usize::try_from(integerArg(args, name, default)?).map_err(|_| {
                exception(
                    "java.lang.UnsupportedOperationException",
                    "negative SNV context",
                )
            })
        };
        if let Some(value) = args.get("mapping-feature").filter(|v| *v != "SNV") {
            return Err(Failure(1,format!("Argument mapping-feature has a bad value: {value}. '{value}' is not a valid value for MappingFeatureEnum. Allowed values are Possible values: {{SNV}} ")));
        }
        Ok(Self {
            limitScore: doubleArg(args, "limit-score", f64::NAN)?,
            copyAttr: Vec::new(),
            snvIdenticalBases: span("snv-identical-bases", 1)?,
            snvIdenticalBasesAfter: span("snv-identical-bases-after", 0)?,
            minScore: doubleArg(args, "min-score", f64::NEG_INFINITY)?,
            maxScore: doubleArg(args, "max-score", f64::INFINITY)?,
            excludeNaNScores: flag("exclude-nan-scores"),
            includeDupReads: flag("include-dup-reads"),
            keepNegatives: flag("keep-negatives"),
            keepSupplementaryAlignments: flag("keep-supplementary-alignments"),
            surroundingMediaQualitySize: number("surrounding-median-quality-size")?,
            surroundingMeanQualitySize: number("surrounding-mean-quality-size")?,
            reportAllAlts: flag("report-all-alts"),
            tagBasesWithAdjacentRefDiff: flag("tag-bases-with-adjacent-ref-diff"),
        })
    }
}

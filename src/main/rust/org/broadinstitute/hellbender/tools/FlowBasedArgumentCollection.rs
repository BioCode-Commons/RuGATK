//! Flow-based options used when decoding the original tp/t0 representation.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr};

pub(crate) struct FlowBasedArgumentCollection {
    pub useT0Tag: bool,
    pub removeLongerThanOneIndels: bool,
    pub removeOneToZeroProbs: bool,
    pub fillingValue: f64,
    pub symmetricIndels: bool,
    pub onlyInsOrDel: bool,
    pub disallowLargerProbs: bool,
    pub lumpProbs: bool,
    pub retainMaxNProbs: bool,
    pub keepBoundaryFlows: bool,
    pub flowMatrixMods: Option<String>,
}
pub(crate) fn non_nullable(name: &str) -> Failure {
    Failure(1, format!("Illegal argument value: Argument '{name}' is not a nullable argument type."))
}

pub(crate) fn integerArg(args: &ParsedArguments<'_>, name: &str, default: i32) -> HtsResult<i32> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    if raw == "null" {
        return Err(non_nullable(name));
    }
    parseInt(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))
}
pub(crate) fn doubleArg(args: &ParsedArguments<'_>, name: &str, default: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    if raw == "null" {
        return Err(non_nullable(name));
    }
    double::parseDouble(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))
}

impl FlowBasedArgumentCollection {
    pub(crate) const ARGUMENTS: [(Spec<'static>, Option<&'static str>); 14] = [
        (Spec::new("flow-use-t0-tag", "", true, false), Some("false")),
        (
            Spec::new("flow-remove-non-single-base-pair-indels", "", true, false),
            Some("false"),
        ),
        (
            Spec::new("flow-remove-one-zero-probs", "", true, false),
            Some("false"),
        ),
        (
            Spec::new("flow-quantization-bins", "", false, false),
            Some("121"),
        ),
        (
            Spec::new("flow-fill-empty-bins-value", "", false, false),
            Some("0.001"),
        ),
        (
            Spec::new("flow-symmetric-indel-probs", "", true, false),
            Some("false"),
        ),
        (
            Spec::new("flow-report-insertion-or-deletion", "", true, false),
            Some("false"),
        ),
        (
            Spec::new("flow-disallow-probs-larger-than-call", "", true, false),
            Some("false"),
        ),
        (Spec::new("flow-lump-probs", "", true, false), Some("false")),
        (
            Spec::new("flow-retain-max-n-probs-base-format", "", true, false),
            Some("false"),
        ),
        (
            Spec::new("flow-probability-scaling-factor", "", false, false),
            Some("10"),
        ),
        (
            Spec::new("flow-order-cycle-length", "", false, false),
            Some("4"),
        ),
        (Spec::new("flow-matrix-mods", "", false, false), None),
        (
            Spec::new("keep-boundary-flows", "", true, false),
            Some("false"),
        ),
    ];

    pub(crate) fn parse(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let flag = |name| args.get(name) == Some("true");
        // These options are parsed by Barclay but unused in the tp path.
        integerArg(args, "flow-quantization-bins", 121)?;
        let fillingValue = doubleArg(args, "flow-fill-empty-bins-value", 0.001)?;
        integerArg(args, "flow-probability-scaling-factor", 10)?;
        integerArg(args, "flow-order-cycle-length", 4)?;
        Ok(Self {
            useT0Tag: flag("flow-use-t0-tag"),
            removeLongerThanOneIndels: flag("flow-remove-non-single-base-pair-indels"),
            removeOneToZeroProbs: flag("flow-remove-one-zero-probs"),
            fillingValue,
            symmetricIndels: flag("flow-symmetric-indel-probs"),
            onlyInsOrDel: flag("flow-report-insertion-or-deletion"),
            disallowLargerProbs: flag("flow-disallow-probs-larger-than-call"),
            lumpProbs: flag("flow-lump-probs"),
            retainMaxNProbs: flag("flow-retain-max-n-probs-base-format"),
            keepBoundaryFlows: flag("keep-boundary-flows"),
            flowMatrixMods: args.get("flow-matrix-mods").map(str::to_owned),
        })
    }
}

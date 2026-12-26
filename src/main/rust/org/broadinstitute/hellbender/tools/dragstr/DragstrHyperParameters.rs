//! Shared DRAGstr sampling parameters. Check argument bounds before opening inputs.
#![allow(non_snake_case)]
use crate::double_sequence::DoubleSequence;
use crate::failure::{Failure, HtsResult};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use rupicard_jdk::java::lang::{double, j_str::JStr};
pub(crate) struct DragstrHyperParameters {
    pub(crate) phredGpValues: DoubleSequence,
    pub(crate) phredApiValues: DoubleSequence,
    pub(crate) phredGopValues: DoubleSequence,
    pub(crate) hetToHomRatio: f64,
    pub(crate) maxPeriod: usize,
    pub(crate) maxRepeatLength: usize,
    pub(crate) minDepth: i32,
    pub(crate) strPadding: i32,
    pub(crate) minMQ: i32,
    pub(crate) minLociCount: usize,
    pub(crate) apiMonothresh: usize,
}
pub(crate) fn integer(
    args: &ParsedArguments,
    key: &str,
    default: i32,
    min: i32,
    max: i32,
) -> HtsResult<i32> {
    let Some(raw) = args.get(key) else {
        return Ok(default);
    };
    let n = crate::apply_bqsr_unique_arguments::integer(key, raw)?;
    if (min..=max).contains(&n) {
        return Ok(n);
    }
    let message = if max == i32::MAX {
        format!("minimum allowed value {min}")
    } else {
        format!("allowed range [{min}, {max}].")
    };
    Err(Failure(
        1,
        format!("Argument {key} has a bad value: {n}. {message}"),
    ))
}
impl DragstrHyperParameters {
    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        let sequence = |key, default| DoubleSequence::new(key, args.get(key).unwrap_or(default));
        let gp = sequence("gp-values", "10:1.0:50")?;
        let api = sequence("api-values", "0:1.0:40")?;
        let gop = sequence("gop-values", "10:.25:50")?;
        let raw = args.get("het-to-hom-ratio").unwrap_or("2.0");
        let ratio=double::parseDouble(&JStr::from(raw)).map_err(|_|Failure(1,format!(
            "Argument het-to-hom-ratio has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))?;
        if ratio < 0.0 || ratio > f64::MAX {
            return Err(Failure(1,format!(
            "Argument het-to-hom-ratio has a bad value: {}. allowed range [0.0, 1.7976931348623157E308].",double::toString(ratio))));
        }
        // DragstrHyperParameters.validate checks the first non-default sequence only.
        if let Some((name, seq)) = [("gp-values", &gp), ("api-values", &api)]
            .into_iter()
            .find(|(key, _)| args.get(key).is_some())
        {
            for &x in seq.toDoubleArray() {
                if !x.is_finite() || x < 0.0 {
                    return Err(Failure(
                        1,
                        format!(
                            "Argument {name} has a bad value: Not a valid Phred value: {}",
                            double::toString(x)
                        ),
                    ));
                }
            }
        } else if !ratio.is_finite() || ratio <= 0.0 {
            return Err(Failure(1,format!("Argument het-to-hom-ratio has a bad value: must be finite and greater than 0 but found {}",double::toString(ratio))));
        }
        Ok(Self {
            phredGpValues: gp,
            phredApiValues: api,
            phredGopValues: gop,
            hetToHomRatio: ratio,
            maxPeriod: integer(args, "max-period", 8, 2, 10)? as usize,
            maxRepeatLength: integer(args, "max-repeats", 20, 2, 100)? as usize,
            minDepth: integer(args, "minimum-depth", 10, i32::MIN, i32::MAX)?,
            strPadding: integer(args, "pileup-padding", 5, i32::MIN, i32::MAX)?,
            minMQ: integer(args, "sampling-min-mq", 20, i32::MIN, i32::MAX)?,
            minLociCount: integer(args, "min-loci-count", 50, 1, i32::MAX)? as usize,
            apiMonothresh: integer(args, "api-mono-threshold", 3, 0, i32::MAX)? as usize,
        })
    }
}

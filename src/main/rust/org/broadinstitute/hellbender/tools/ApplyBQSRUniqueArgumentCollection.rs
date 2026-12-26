#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double::parseDouble, integer::parseInt, j_str::JStr};
pub(crate) const ARGUMENTS: [Spec<'static>; 6] = [
    Spec::new("quantize-quals", "", false, false),
    Spec::new("static-quantized-quals", "", false, true),
    Spec::new("round-down-quantized", "", true, false),
    Spec::new("emit-original-quals", "", true, false),
    Spec::new("global-qscore-prior", "", false, false),
    Spec::new("allow-missing-read-group", "", true, false),
];
pub(crate) fn integer(key: &str, value: &str) -> HtsResult<i32> {
    parseInt(&JStr::from(value)).map_err(|_|Failure(1,format!("Argument {key} has a bad value: {value}. Failure constructing 'Integer' from the string '{value}'.")))
}
pub(crate) struct ApplyBQSRUniqueArgumentCollection {
    pub(crate) quantizationLevels: i32,
    pub(crate) staticQuantizationQuals: Vec<i32>,
    pub(crate) roundDown: bool,
    pub(crate) emitOriginalQuals: bool,
    pub(crate) globalQScorePrior: f64,
    pub(crate) allowMissingReadGroups: bool,
}
impl ApplyBQSRUniqueArgumentCollection {
    pub(crate) fn toApplyBQSRArgumentCollection(
        self,
        bqsrArgs: &crate::recalibration_arguments::RecalibrationArgumentCollection,
    ) -> crate::apply_bqsr_arguments::ApplyBQSRArgumentCollection {
        crate::apply_bqsr_arguments::ApplyBQSRArgumentCollection {
            unique: self,
            PRESERVE_QSCORES_LESS_THAN: bqsrArgs.PRESERVE_QSCORES_LESS_THAN,
            useOriginalBaseQualities: bqsrArgs.useOriginalBaseQualities,
        }
    }

    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        let quantizationLevels =
            integer("quantize-quals", args.get("quantize-quals").unwrap_or("0"))?;
        let staticQuantizationQuals = args
            .values("static-quantized-quals")
            .iter()
            .map(|v| integer("static-quantized-quals", v))
            .collect::<HtsResult<Vec<_>>>()?;
        let raw = args.get("global-qscore-prior").unwrap_or("-1.0");
        let globalQScorePrior=parseDouble(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument global-qscore-prior has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))?;
        if args.has("quantize-quals") {
            let conflicts = ["static-quantized-quals", "round-down-quantized"]
                .into_iter()
                .filter(|k| args.has(k))
                .collect::<Vec<_>>();
            if !conflicts.is_empty() {
                return Err(Failure(1,format!("Argument 'quantize-quals' cannot be used in conjunction with argument(s) {}",conflicts.join(" "))));
            }
        }
        Ok(Self {
            quantizationLevels,
            staticQuantizationQuals,
            globalQScorePrior,
            roundDown: args.get("round-down-quantized") == Some("true"),
            emitOriginalQuals: args.get("emit-original-quals") == Some("true"),
            allowMissingReadGroups: args.get("allow-missing-read-group") == Some("true"),
        })
    }
}

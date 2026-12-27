//! Shared arguments in the original Barclay conversion order.
//! Only the splice window and lookahead have a @minValue constraint.
use super::{options::*, Failure, HtsResult, ParsedArguments};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

pub(super) const FORMAT_NAMES: &[&str] = &["VCF", "MAF", "SEG"];
const SELECTION_MODES: &[&str] = &["BEST_EFFECT", "CANONICAL", "ALL"];

pub(super) struct BaseFuncotatorArgumentCollection {
    pub outputFormatType: &'static str,
    pub transcriptSelectionMode: &'static str,
    pub minNumBasesForValidSegment: i32,
    pub spliceSiteWindow: i32,
    pub lookaheadFeatureCachingInBp: i32,
}
pub(super) fn int_arg(args: &ParsedArguments<'_>, name: &str, default: i32) -> HtsResult<i32> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    parseInt(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))
}
impl BaseFuncotatorArgumentCollection {
    pub fn parse(args: &ParsedArguments<'_>, default_format: &'static str) -> HtsResult<Self> {
        let choice = |name: &str,
                      ty: &str,
                      choices: &'static [&'static str],
                      fallback: &'static str|
         -> HtsResult<&'static str> {
            let raw = args.get(name).unwrap_or(fallback);
            choices.iter().copied().find(|&v|v==raw).ok_or_else(||Failure(1,format!("Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {ty}. Allowed values are Possible values: {{{}}} ",choices.join(", "))))
        };
        let outputFormatType = choice(
            OUTPUT_FORMAT_LONG_NAME,
            "OutputFormatType",
            FORMAT_NAMES,
            default_format,
        )?;
        let transcriptSelectionMode = choice(
            TRANSCRIPT_SELECTION_MODE_LONG_NAME,
            "TranscriptSelectionMode",
            SELECTION_MODES,
            "CANONICAL",
        )?;
        let minNumBasesForValidSegment = int_arg(args, MIN_NUM_BASES_FOR_SEGMENT_FUNCOTATION, 150)?;
        let spliceSiteWindow = int_arg(args, SPLICE_SITE_WINDOW_SIZE, 2)?;
        let lookaheadFeatureCachingInBp = int_arg(args, LOOKAHEAD_CACHE_IN_BP_NAME, 100000)?;
        for (name, val) in [
            (LOOKAHEAD_CACHE_IN_BP_NAME, lookaheadFeatureCachingInBp),
            (SPLICE_SITE_WINDOW_SIZE, spliceSiteWindow),
        ] {
            if val < 0 {
                return Err(Failure(
                    1,
                    format!("Argument {name} has a bad value: {val}. minimum allowed value 0"),
                ));
            }
        }
        Ok(Self {
            outputFormatType,
            transcriptSelectionMode,
            minNumBasesForValidSegment,
            spliceSiteWindow,
            lookaheadFeatureCachingInBp,
        })
    }
}

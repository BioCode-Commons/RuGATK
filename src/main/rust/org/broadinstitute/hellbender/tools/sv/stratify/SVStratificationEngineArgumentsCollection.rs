//! Shared arguments for SVStratificationEngine.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    failure::{Failure, HtsResult},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
const FRACTION: &str = "stratify-overlap-fraction";
const ENDPOINTS: &str = "stratify-num-breakpoint-overlaps";
const INTERCHROM: &str = "stratify-num-breakpoint-overlaps-interchromosomal";
pub(crate) const TRACKS: &str = "track-intervals";
pub(crate) const NAMES: &str = "track-name";
pub(crate) const CONFIG: &str = "stratify-config";
pub(crate) const OPTIONS: &[Spec<'static>] = &[
    Spec::new(TRACKS, "", false, true).taggable(),
    Spec::new(NAMES, "", false, true),
    Spec::new(FRACTION, "", false, false),
    Spec::new(ENDPOINTS, "", false, false),
    Spec::new(INTERCHROM, "", false, false),
];
pub(crate) struct SVStratificationEngineArgumentsCollection {
    pub(crate) overlapFraction: f64,
    pub(crate) numBreakpointOverlaps: i32,
    pub(crate) numBreakpointOverlapsInterchrom: i32,
}
impl SVStratificationEngineArgumentsCollection {
    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        let overlapFraction=match args.get(FRACTION) {
            Some(raw)=>double::parseDouble(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {FRACTION} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))?,
            None=>0.0,
        };
        let parse = |key: &str| {
            args.get(key)
                .map(|v| integer(key, v))
                .transpose()
                .map(|x| x.unwrap_or(1))
        };
        let numBreakpointOverlaps = parse(ENDPOINTS)?;
        let numBreakpointOverlapsInterchrom = parse(INTERCHROM)?;
        for (key, n, low, high) in [
            (FRACTION, overlapFraction, 0.0, 1.0),
            (ENDPOINTS, f64::from(numBreakpointOverlaps), 0.0, 2.0),
            (
                INTERCHROM,
                f64::from(numBreakpointOverlapsInterchrom),
                1.0,
                2.0,
            ),
        ] {
            if n < low || n > high {
                let raw = args.get(key).unwrap_or_default();
                let bounds = if key == FRACTION {
                    format!("[{low:.1}, {high:.1}]")
                } else {
                    format!("[{low}, {high}]")
                };
                return Err(Failure(
                    1,
                    format!("Argument {key} has a bad value: {raw}. allowed range {bounds}."),
                ));
            }
        }
        Ok(Self {
            overlapFraction,
            numBreakpointOverlaps,
            numBreakpointOverlapsInterchrom,
        })
    }
}

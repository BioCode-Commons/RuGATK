//! CallCopyRatioSegments.java, local SAM-prefixed segment tables and IGV export.
#![allow(non_snake_case)]
use crate::{
    called_copy_ratio_segment::CalledCopyRatioSegment,
    called_copy_ratio_segment_collection::CalledCopyRatioSegmentCollection,
    called_legacy_segment::CalledLegacySegment,
    called_legacy_segment_collection::CalledLegacySegmentCollection,
    copy_number_argument_validation_utils::{illegalArgument, validateOutputFiles},
    copy_number_sample_metadata::SampleMetadata,
    copy_ratio_segment_collection::CopyRatioSegmentCollection,
    failure::{Failure, HtsResult},
    simple_copy_ratio_caller::SimpleCopyRatioCaller,
    variant_walker::native::{report, user},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{
    ffi::OsStr,
    path::{Path, PathBuf},
    process::ExitCode,
};

pub const NEUTRAL_SEGMENT_COPY_RATIO_LOWER_BOUND_LONG_NAME: &str =
    "neutral-segment-copy-ratio-lower-bound";
pub const NEUTRAL_SEGMENT_COPY_RATIO_UPPER_BOUND_LONG_NAME: &str =
    "neutral-segment-copy-ratio-upper-bound";
pub const OUTLIER_NEUTRAL_SEGMENT_COPY_RATIO_Z_SCORE_THRESHOLD_LONG_NAME: &str =
    "outlier-neutral-segment-copy-ratio-z-score-threshold";
pub const CALLING_COPY_RATIO_Z_SCORE_THRESHOLD_LONG_NAME: &str =
    "calling-copy-ratio-z-score-threshold";
pub const LEGACY_SEGMENTS_FILE_SUFFIX: &str = ".igv.seg";

const FIELDS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new(
        NEUTRAL_SEGMENT_COPY_RATIO_LOWER_BOUND_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        NEUTRAL_SEGMENT_COPY_RATIO_UPPER_BOUND_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        OUTLIER_NEUTRAL_SEGMENT_COPY_RATIO_Z_SCORE_THRESHOLD_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        CALLING_COPY_RATIO_Z_SCORE_THRESHOLD_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

fn nonnegative(args: &ParsedArguments, name: &str, default: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    let value = double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
    )))?;
    if value < 0.0 {
        return Err(Failure(
            1,
            format!(
                "Argument {name} has a bad value: {}. minimum allowed value 0.0",
                double::toString(value)
            ),
        ));
    }
    Ok(value)
}

fn createCalledLegacySegmentsFile(output: &Path) -> HtsResult<PathBuf> {
    let absolute = std::env::current_dir().map_err(user)?.join(output);
    let filename = absolute
        .file_name()
        .and_then(OsStr::to_str)
        .ok_or_else(|| user("Invalid output filename."))?;
    let stem = filename.rsplit_once('.').map_or(filename, |(stem, _)| stem);
    Ok(absolute.with_file_name(format!("{stem}{LEGACY_SEGMENTS_FILE_SUFFIX}")))
}

fn validateArguments(input: &Path, output: &Path, lower: f64, upper: f64) -> HtsResult<PathBuf> {
    if !(lower < upper) {
        return Err(illegalArgument(format!(
            "Copy-neutral lower bound ({NEUTRAL_SEGMENT_COPY_RATIO_LOWER_BOUND_LONG_NAME}) must be less than upper bound ({NEUTRAL_SEGMENT_COPY_RATIO_UPPER_BOUND_LONG_NAME})."
        )));
    }
    if input.to_string_lossy().starts_with("gs://") || output.to_string_lossy().starts_with("gs://")
    {
        return Err(Failure(
            69,
            "GCS copy-ratio segments are unavailable in the JVM-free build.".into(),
        ));
    }
    if !input.exists() {
        let absolute = std::env::current_dir().map_err(user)?.join(input);
        return Err(user(format!(
            "Couldn't read file {}. Error was: The input file does not exist.",
            absolute.display()
        )));
    }
    let legacy = createCalledLegacySegmentsFile(output)?;
    validateOutputFiles(&[output, &legacy])?;
    Ok(legacy)
}

fn convert(segment: &CalledCopyRatioSegment, sampleName: &str) -> HtsResult<CalledLegacySegment> {
    CalledLegacySegment::new(
        sampleName,
        segment.getInterval().clone(),
        segment.getNumPoints(),
        segment.getMeanLog2CopyRatio(),
        segment.getCall(),
    )
}

fn createCalledLegacySegmentCollection(
    segments: &CalledCopyRatioSegmentCollection,
) -> HtsResult<CalledLegacySegmentCollection> {
    let metadata = segments.getMetadata();
    let legacy = segments
        .getRecords()
        .iter()
        .map(|s| convert(s, metadata.getSampleName()))
        .collect::<HtsResult<Vec<_>>>()?;
    CalledLegacySegmentCollection::new(metadata.clone(), legacy)
}

fn doWork(args: &ParsedArguments) -> HtsResult<()> {
    let input = Path::new(args.get("input").ok_or("Input file required")?);
    let output = Path::new(args.get("output").ok_or("Output file required")?);
    let lower = nonnegative(args, NEUTRAL_SEGMENT_COPY_RATIO_LOWER_BOUND_LONG_NAME, 0.9)?;
    let upper = nonnegative(args, NEUTRAL_SEGMENT_COPY_RATIO_UPPER_BOUND_LONG_NAME, 1.1)?;
    let outlier = nonnegative(
        args,
        OUTLIER_NEUTRAL_SEGMENT_COPY_RATIO_Z_SCORE_THRESHOLD_LONG_NAME,
        2.0,
    )?;
    let threshold = nonnegative(args, CALLING_COPY_RATIO_Z_SCORE_THRESHOLD_LONG_NAME, 2.0)?;
    let outputCalledLegacySegmentsFile = validateArguments(input, output, lower, upper)?;
    let copyRatioSegments = CopyRatioSegmentCollection::fromFile(input)?;
    let calledCopyRatioSegments =
        SimpleCopyRatioCaller::new(&copyRatioSegments, lower, upper, outlier, threshold)?
            .makeCalls()?;
    calledCopyRatioSegments.write(output)?;
    createCalledLegacySegmentCollection(&calledCopyRatioSegments)?
        .write(&outputCalledLegacySegmentsFile)
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let parsed = CommandLineArgumentParser::new(FIELDS)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    doWork(&parsed)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}

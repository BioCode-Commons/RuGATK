#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::integer,
    exome_standard_argument_definitions::{SEGMENT_FILE_LONG_NAME, SEGMENT_FILE_SHORT_NAME},
    failure::{Failure, HtsResult},
    merge_annotated_regions::run,
    reference_context_native::ReferenceContext,
    region_annotated_interval_collection::AnnotatedIntervalCollection,
    simple_germline_tagger::tagTumorSegmentsWithGermlineActivity,
    variant_walker::native::report,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, path::Path, process::ExitCode};

pub const MATCHED_NORMAL_SEGMENT_FILE_LONG_NAME: &str = "called-matched-normal-seg-file";
pub const DEFAULT_GERMLINE_TAG_PADDING_IN_BP: i32 = 1000;
pub const PADDING_IN_BP_LONG_NAME: &str = "endpoint-padding";
pub const GERMLINE_TAG_HEADER: &str = "POSSIBLE_GERMLINE";
pub const INPUT_CALL_HEADER: &str = "input-call-header";
const FIELDS: &[Spec<'static>] = &[
    Spec::new("reference", "R", false, false).required(),
    Spec::new(SEGMENT_FILE_LONG_NAME, SEGMENT_FILE_SHORT_NAME, false, false).required(),
    Spec::new(MATCHED_NORMAL_SEGMENT_FILE_LONG_NAME, "", false, false).required(),
    Spec::new(PADDING_IN_BP_LONG_NAME, "", false, false),
    Spec::new(INPUT_CALL_HEADER, "", false, false),
    Spec::new("reciprocal-threshold", "", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

fn traverse(
    args: &ParsedArguments,
    reference: Option<&ReferenceContext>,
    input: &Path,
    output: &Path,
) -> HtsResult<()> {
    let normal = args
        .get(MATCHED_NORMAL_SEGMENT_FILE_LONG_NAME)
        .ok_or("Missing normal segment file")?;
    if normal.contains("://") {
        return Err(Failure(
            69,
            "Only local segment files are supported.".into(),
        ));
    }
    let padding = integer(
        args,
        PADDING_IN_BP_LONG_NAME,
        DEFAULT_GERMLINE_TAG_PADDING_IN_BP,
    )?;
    let key = JStr::from(args.get(INPUT_CALL_HEADER).unwrap_or("CALL"));
    let reciprocal = args.get("reciprocal-threshold").map(|raw|
        double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1,format!(
            "Argument reciprocal-threshold has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
        )))).transpose()?.unwrap_or(0.75);
    let dictionary = reference
        .ok_or("Missing reference")?
        .getSequenceDictionary()?;
    let (header, mut annotations, tumor) =
        AnnotatedIntervalCollection::fromPath(input, None)?.intoParts();
    let (_, _, normal) =
        AnnotatedIntervalCollection::fromPath(Path::new(normal), None)?.intoParts();
    let outputName = JStr::from(GERMLINE_TAG_HEADER);
    let tagged = tagTumorSegmentsWithGermlineActivity(
        tumor,
        normal,
        &key,
        dictionary,
        &outputName,
        padding,
        reciprocal,
    )?;
    annotations.push(outputName);
    AnnotatedIntervalCollection::create(tagged, header, annotations)?.write(output)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(run(args, FIELDS, traverse))
}

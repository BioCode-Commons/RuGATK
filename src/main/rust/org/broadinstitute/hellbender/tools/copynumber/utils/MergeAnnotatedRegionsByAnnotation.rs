#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::{illegalArgument, integer},
    failure::{Failure, HtsResult},
    merge_annotated_regions::{run, DEFAULT_SEPARATOR},
    reference_context_native::ReferenceContext,
    region_annotated_interval_collection::AnnotatedIntervalCollection,
    region_annotated_interval_header::AnnotatedIntervalHeader,
    region_annotated_interval_utils::mergeRegionsByAnnotation,
    region_annotated_interval_writer::AnnotatedIntervalWriter,
    simple_annotated_interval_writer::SimpleAnnotatedIntervalWriter,
    variant_walker::native::report,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_set::HashSet};
use std::{ffi::OsStr, path::Path, process::ExitCode};

pub const ANNOTATIONS_TO_MATCH: &str = "annotations-to-match";
pub const MAX_MERGE_DISTANCE: &str = "max-merge-distance";

const FIELDS: &[Spec<'static>] = &[
    Spec::new("reference", "R", false, false),
    Spec::new("segments", "", false, false).required(),
    Spec::new(ANNOTATIONS_TO_MATCH, "", false, true).required(),
    Spec::new(MAX_MERGE_DISTANCE, "", false, false),
    Spec::new("output-contig-column", "", false, false),
    Spec::new("output-start-column", "", false, false),
    Spec::new("output-end-column", "", false, false),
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
    let max = integer(args, MAX_MERGE_DISTANCE, 1_000_000)?;
    let annotations = args
        .values(ANNOTATIONS_TO_MATCH)
        .iter()
        .map(|s| JStr::from(s.as_str()))
        .collect::<Vec<_>>();
    let (_, columns, records) = AnnotatedIntervalCollection::fromPath(input, None)?.intoParts();
    if annotations.iter().any(|k| !columns.contains(k)) {
        let unsupported = |_| {
            Failure(
                69,
                "Unsupported Java HashSet collision tree in error formatting.".into(),
            )
        };
        let requested = HashSet::fromCollection(annotations).map_err(unsupported)?;
        let missing = requested
            .iter()
            .map_err(unsupported)?
            .filter(|k| !columns.contains(k))
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ");
        return Err(illegalArgument(format!("Input file did not have all of the specified annotations.  Missing annotations were: {missing}")));
    }
    let dictionary = reference.ok_or_else(|| illegalArgument(
        "Sequence dictionary not available in the input file nor specified in a reference parameter.  Please specify a reference with the -R parameter for this input file."
    ))?.getSequenceDictionary()?;
    let merged =
        mergeRegionsByAnnotation(records, dictionary, &annotations, DEFAULT_SEPARATOR, max)?;
    let first = merged.first().ok_or_else(|| {
        Failure(
            3,
            "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
        )
    })?;
    let header = AnnotatedIntervalHeader::new(
        args.get("output-contig-column").unwrap_or("CONTIG").into(),
        args.get("output-start-column").unwrap_or("START").into(),
        args.get("output-end-column").unwrap_or("END").into(),
        first.getAnnotations().keys().cloned().collect(),
        None,
    );
    let mut writer = SimpleAnnotatedIntervalWriter::new(output)?;
    writer.writeHeader(&header)?;
    for region in &merged {
        writer.add(region)?;
    }
    writer.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(run(args, FIELDS, traverse))
}

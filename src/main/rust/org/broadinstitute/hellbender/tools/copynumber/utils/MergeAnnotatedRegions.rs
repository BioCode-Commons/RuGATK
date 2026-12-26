#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_context_native::ReferenceContext,
    region_annotated_interval_collection::AnnotatedIntervalCollection,
    region_annotated_interval_utils::mergeRegions,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};

pub(crate) const DEFAULT_SEPARATOR: &str = "__";

const FIELDS: &[Spec<'static>] = &[
    Spec::new("reference", "R", false, false).required(),
    Spec::new("segments", "", false, false).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

pub(crate) fn run(
    raw: &[impl AsRef<OsStr>],
    specs: &[Spec<'static>],
    traverse: impl FnOnce(&ParsedArguments, Option<&ReferenceContext>, &Path, &Path) -> HtsResult<()>,
) -> HtsResult<()> {
    let raw = raw
        .iter()
        .map(|v| {
            v.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let args = CommandLineArgumentParser::new(specs)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    crate::command_line_program_native::checkTempDir(args.get("tmp-dir"))?;
    let input = args.get("segments").ok_or("Missing segments")?;
    let output = args.get("output").ok_or("Missing output")?;
    if [input, output].iter().any(|p| p.contains("://")) {
        return Err(Failure(
            69,
            "Only local annotated interval paths are available.".into(),
        ));
    }
    let reference = args
        .get("reference")
        .map(|file| {
            let path = HtsPath::new(file).map_err(user)?;
            ReferenceContext::new(path.toPath().map_err(user)?)
        })
        .transpose()?;
    let result = traverse(
        &args,
        reference.as_ref(),
        Path::new(input),
        Path::new(output),
    );
    if let Some(r) = reference {
        r.close()?;
    }
    result
}

fn traverse(
    _: &ParsedArguments,
    reference: Option<&ReferenceContext>,
    segmentFile: &Path,
    outputFile: &Path,
) -> HtsResult<()> {
    let dictionary = reference
        .ok_or("Missing reference")?
        .getSequenceDictionary()?;
    let (header, annotations, records) =
        AnnotatedIntervalCollection::fromPath(segmentFile, None)?.intoParts();
    let merged = mergeRegions(records, dictionary, DEFAULT_SEPARATOR)?;
    AnnotatedIntervalCollection::create(merged, header, annotations)?.write(outputFile)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(run(args, FIELDS, traverse))
}

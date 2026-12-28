//! GetSampleName.java, GATK 4.7.0.0. The tool only consumes the merged
//! header. In particular, a requested interval does not require a BAM index.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    main_program::ToolUsage,
    read_headers_native::{self, HeaderOutput},
};
use ruhtsjdk::htsjdk::{
    samtools::SAMFileHeader,
    tribble::gff::Gff3Writer,
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
use std::{collections::HashSet, ffi::OsString, fmt::Display, io::Write, process::ExitCode};

fn user_error(reason: impl Display) -> Failure {
    Failure(2, reason.to_string())
}
fn runtime(reason: impl Display) -> Failure {
    Failure(3, reason.to_string())
}

pub(crate) fn urlEncode(sample: &str) -> String {
    // RuHTSJDK applies Java's UTF-8 form escaping with one exception for
    // GFF3. Restore the form encoding of space, after escaping literal '+'.
    Gff3Writer::encodeString(sample).replace(' ', "+")
}

fn onTraversalStart(header: &SAMFileHeader, output: &HeaderOutput<'_>, encode: bool) -> HtsResult<()> {
    let groups = header.getReadGroups();
    if groups.is_empty() {
        return Err(user_error(
            "Bad input: The given bam input has no sample names.",
        ));
    }
    let mut seen = HashSet::with_capacity(groups.len());
    let names = groups
        .iter()
        .map(|group| group.getSample())
        .filter(|&name| seen.insert(name))
        .collect::<Vec<_>>();
    // Match the side effect of opening/truncating the file before mapping
    // names. A missing SM and an empty string have different semantics.
    let mut stream = output.getOutputStream("outputSampleNameFile")?;
    let mut text = String::new();
    for (i, name) in names.into_iter().enumerate() {
        if i != 0 {
            text.push('\n');
        }
        if encode {
            let name = name.ok_or_else(|| runtime("java.lang.NullPointerException"))?;
            text.push_str(&urlEncode(name));
        } else {
            text.push_str(name.unwrap_or("null"));
        }
    }
    stream
        .write_all(text.as_bytes())
        .and_then(|_| stream.flush())
        .map_err(|_| user_error(format!("Could not write to output file {output}.")))
}

const EXTRA: &[ArgumentSpec<'static>] =
    &[ArgumentSpec::new("use-url-encoding", "encode", true, false)];

fn apply(header: &SAMFileHeader, output: &HeaderOutput<'_>, args: &ParsedArguments<'_>) -> HtsResult<()> {
    onTraversalStart(header, output, args.get("use-url-encoding") == Some("true"))
}

pub(crate) fn execute(args: &[String]) -> HtsResult<()> {
    read_headers_native::execute(args, ToolUsage::GetSampleName, EXTRA, apply)
}

pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    read_headers_native::run_os(argv, ToolUsage::GetSampleName, EXTRA, apply)
}

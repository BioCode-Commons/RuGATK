//! GetSampleName.java, GATK 4.7.0.0. The tool only consumes the merged
//! header. In particular, a requested interval does not require a BAM index.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    main_program::ToolUsage,
    read_headers_native::{HeaderCommand, HeaderOutput},
};
use ruhtsjdk::htsjdk::{
    samtools::SAMFileHeader,
    tribble::gff::Gff3Writer,
};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec;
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

/// Rust strings and HTSJDK's escaping routine both use this encoding.
pub const STANDARD_ENCODING: &str = "UTF-8";
pub const URL_ENCODING_LONG_NAME: &str = "use-url-encoding";
pub const URL_ENCODING_SHORT_NAME: &str = "encode";

struct GetSampleName<'a> {
    outputSampleNameFile: HeaderOutput<'a>,
    urlEncode: bool,
}

impl<'a> GetSampleName<'a> {
    fn new(outputSampleNameFile: HeaderOutput<'a>, urlEncode: bool) -> Self {
        Self { outputSampleNameFile, urlEncode }
    }

    // The original performs all work in onTraversalStart. Do not walk reads.
    fn traverse(&self) {}

    const fn requiresReads() -> bool {
        true
    }

    fn onTraversalStart(&self, header: &SAMFileHeader) -> HtsResult<()> {
        let output = &self.outputSampleNameFile;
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
            if self.urlEncode {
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
}

const COMMAND: HeaderCommand = HeaderCommand {
    usage: ToolUsage::GetSampleName,
    requiresReads: GetSampleName::requiresReads(),
    extra: &[ArgumentSpec::new(URL_ENCODING_LONG_NAME, URL_ENCODING_SHORT_NAME, true, false)],
    apply: |header, output, args| {
        let tool = GetSampleName::new(output, args.get(URL_ENCODING_LONG_NAME) == Some("true"));
        tool.onTraversalStart(header)?;
        tool.traverse();
        Ok(())
    },
};

/// Keep the library's original Result interface without starting a separate worker.
pub fn run(args: &[String]) -> Result<(), String> {
    let argv: Vec<_> = std::iter::once("GetSampleName").chain(args.iter().map(String::as_str)).collect();
    crate::main_program::globalRequest(&argv)
        .unwrap_or_else(|| COMMAND.execute(args))
        .map_err(|err| err.1)
}

pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    COMMAND.run_os(argv)
}

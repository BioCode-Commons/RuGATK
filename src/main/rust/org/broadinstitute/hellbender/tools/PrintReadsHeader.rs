//! GATK 4.7.0.0 PrintReadsHeader.traverse writes the re-encoded merged
//! header, including any sort-order, program and read-group adjustments.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    main_program::ToolUsage,
    read_headers_native::{HeaderCommand, HeaderOutput},
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMTextHeaderCodec};
use std::{ffi::OsString, io::BufWriter, process::ExitCode};

struct PrintReadsHeader<'a> {
    outputFile: HeaderOutput<'a>,
}

impl<'a> PrintReadsHeader<'a> {
    fn new(outputFile: HeaderOutput<'a>) -> Self {
        Self { outputFile }
    }

    const fn requiresReads() -> bool {
        true
    }

    fn traverse(&self, header: &SAMFileHeader, info: bool) -> HtsResult<()> {
        let output = &self.outputFile;
        let stream = output.getOutputStream("outputFile")?;
        // SAMTextHeaderCodec flushes the writer after the final line.
        SAMTextHeaderCodec::new()
            .encode(&mut BufWriter::new(stream), header)
            .map_err(|e| Failure(2, format!("Error writing reads header to {output}: {e}")))?;
        if info {
            eprintln!("Successfully wrote reads header to destination: {output}");
        }
        Ok(())
    }
}

pub(crate) const COMMAND: HeaderCommand = HeaderCommand {
    usage: ToolUsage::PrintReadsHeader,
    requiresReads: PrintReadsHeader::requiresReads(),
    extra: &[],
    apply: |header, output, args| {
        let info = matches!(args.get("verbosity").unwrap_or("INFO"), "DEBUG" | "INFO");
        PrintReadsHeader::new(output).traverse(header, info)
    },
};

pub fn run(args: &[String]) -> ExitCode {
    crate::run_read_cli("PrintReadsHeader", args)
}

pub fn run_os(argv: &[OsString]) -> ExitCode {
    if let Some(result) = crate::main_program::namedRequest("PrintReadsHeader", argv) {
        return crate::variant_walker::native::report(result);
    }
    COMMAND.run_os(argv)
}

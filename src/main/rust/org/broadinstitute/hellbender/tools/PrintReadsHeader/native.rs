//! GATK 4.7.0.0 PrintReadsHeader.traverse writes the re-encoded merged
//! header, including any sort-order, program and read-group adjustments.
use crate::{
    failure::{Failure, HtsResult},
    main_program::ToolUsage,
    read_headers_native,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMFileHeader, SAMTextHeaderCodec},
};
use std::{ffi::OsString, io::BufWriter, process::ExitCode};

pub(crate) fn traverse(header: &SAMFileHeader, output: &str, info: bool) -> HtsResult<()> {
    let path = HtsPath::new(output).map_err(|e| Failure(2, e.to_string()))?;
    let stream = path
        .getOutputStream()
        .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?;
    // SAMTextHeaderCodec flushes the writer after the final line.
    SAMTextHeaderCodec::new()
        .encode(&mut BufWriter::new(stream), header)
        .map_err(|e| Failure(2, format!("Error writing reads header to {output}: {e}")))?;
    if info {
        eprintln!("Successfully wrote reads header to destination: {output}");
    }
    Ok(())
}

pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    read_headers_native::run_os(argv, ToolUsage::PrintReadsHeader, &[], |header, output, args| {
        let info = matches!(args.get("verbosity").unwrap_or("INFO"), "DEBUG" | "INFO");
        traverse(header, output, info)
    })
}

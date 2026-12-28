//! GATK 4.7.0.0 ConvertHeaderlessHadoopBamShardToBam.java.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    spark_utils::convertHeaderlessHadoopBamShardToBamWithInput,
};
use ruhtsjdk::htsjdk::samtools::{SamReader, SamReaderFactory, ValidationStringency};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};

pub const BAM_SHARD_LONG_NAME: &str = "bam-shard";
pub const BAM_WITH_HEADER_LONG_NAME: &str = "bam-with-header";
pub const OUTPUT_LONG_NAME: &str = "output";
pub const OUTPUT_SHORT_NAME: &str = "O";

const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new(BAM_SHARD_LONG_NAME, "", false, false).required(),
    Spec::new(BAM_WITH_HEADER_LONG_NAME, "", false, false).required(),
    Spec::new(OUTPUT_LONG_NAME, OUTPUT_SHORT_NAME, false, false).required(),
];

pub fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    // A scalar "null" counts as present for a required File. Each field
    // fails only when dereferenced, in header, destination, shard order.
    let bamShard = args.get(BAM_SHARD_LONG_NAME).ok_or("Missing BAM shard")?;
    let bamWithHeader = args.get(BAM_WITH_HEADER_LONG_NAME).ok_or("Missing BAM header")?;
    let outputBam = args.get(OUTPUT_LONG_NAME).ok_or("Missing output")?;
    if bamWithHeader == "null" {
        return Err(Failure(3, r#"java.lang.NullPointerException: Cannot invoke "java.nio.file.Path.getFileName()" because "samPath" is null"#.into()));
    }
    let bamWithHeader = Path::new(bamWithHeader);
    let mut factory = SamReaderFactory::makeDefault();
    factory.setValidationStringency(ValidationStringency::SILENT);
    let mut headerReader = factory.openPath(bamWithHeader).map_err(|e| {
        use ruhtsjdk::htsjdk::samtools::{SamReaderError, SamReaderFactoryError};
        use std::io::ErrorKind;
        // Preserve the cause from the open itself. A second metadata query
        // can see a different path if the failed input has since moved.
        let reason = match &e {
            SamReaderFactoryError::Reader(SamReaderError::Io(io)) => match io.kind() {
                ErrorKind::NotFound => "No such file or directory",
                ErrorKind::IsADirectory => "Is a directory",
                _ => return exception(e.className(), e),
            },
            _ => return exception(e.className(), e),
        };
        let cause = format!("java.io.FileNotFoundException: {} ({reason})", bamWithHeader.display());
        exception("htsjdk.samtools.util.RuntimeIOException", format_args!("{cause}\nCaused by: {cause}"))
    })?;
    let header = headerReader.getSharedFileHeader();
    headerReader.close().map_err(|_| {
        let absolute = std::env::current_dir()
            .unwrap_or_default()
            .join(bamWithHeader);
        Failure(
            2,
            format!("Error reading header from {}", absolute.display()),
        )
    })?;
    let header = header.ok_or("Missing BAM header")?;
    if outputBam == "null" {
        return Err(Failure(3, "java.lang.NullPointerException".into()));
    }
    // The restored header is compressed. Copy each shard member unchanged.
    convertHeaderlessHadoopBamShardToBamWithInput(
        (bamShard != "null").then(|| Path::new(bamShard)), &header, Path::new(outputBam),
    )
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    crate::command_line_program_native::runFileCommand(
        args, ARGUMENTS, crate::main_program::ToolUsage::ConvertHeaderlessHadoopBamShardToBam,
        "ConvertHeaderlessHadoopBamShardToBam", crate::tool_status::ToolStatus::Beta, doWork,
    )
}

//! GATK 4.7.0.0 ConvertHeaderlessHadoopBamShardToBam.java.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{exception, run_cli_with_level},
    spark_utils::convertHeaderlessHadoopBamShardToBam,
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
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

pub fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let bamShard = Path::new(args.get(BAM_SHARD_LONG_NAME).ok_or("Missing BAM shard")?);
    let bamWithHeader = Path::new(
        args.get(BAM_WITH_HEADER_LONG_NAME)
            .ok_or("Missing BAM header")?,
    );
    let outputBam = Path::new(args.get(OUTPUT_LONG_NAME).ok_or("Missing output")?);
    let mut factory = SamReaderFactory::makeDefault();
    factory.setValidationStringency(ValidationStringency::SILENT);
    let mut headerReader = factory.openPath(bamWithHeader).map_err(|e| {
        if matches!(bamWithHeader.try_exists(), Ok(false)) {
            return exception(
                "htsjdk.samtools.util.RuntimeIOException",
                format!(
                    "java.io.FileNotFoundException: {} (No such file or directory)",
                    bamWithHeader.display()
                ),
            );
        }
        if bamWithHeader.is_dir() {
            return exception(
                "htsjdk.samtools.util.RuntimeIOException",
                format!(
                    "java.io.FileNotFoundException: {} (Is a directory)",
                    bamWithHeader.display()
                ),
            );
        }
        exception(e.className(), e)
    })?;
    let header = headerReader
        .getSharedFileHeader()
        .ok_or("Missing BAM header")?;
    headerReader.close().map_err(|_| {
        let absolute = std::env::current_dir()
            .unwrap_or_default()
            .join(bamWithHeader);
        Failure(
            2,
            format!("Error reading header from {}", absolute.display()),
        )
    })?;
    // The restored header is compressed. Copy each shard member unchanged.
    convertHeaderlessHadoopBamShardToBam(bamShard, &header, outputBam)
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli_with_level(args, ARGUMENTS, crate::gkl_bgzf::Level::Launcher, doWork)
}

//! Gather scattered BQSR reports, retaining the input ordering of additions.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    queryname_sam::{exception, run_cli_with_level},
    recalibration_report::RecalibrationReport,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsString, path::Path, process::ExitCode};

const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, true).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    run_cli_with_level(argv, ARGUMENTS, crate::gkl_bgzf::Level::Launcher, doWork)
}
fn doWork(args: &ParsedArguments) -> HtsResult<()> {
    let inputs = args.values("input");
    let output = Path::new(args.get("output").ok_or("Missing output")?);
    for input in inputs {
        IOUtil::assertFileIsReadable(Path::new(input)).map_err(|e| exception(e.className(), e))?;
    }
    IOUtil::assertFileIsWritable(output).map_err(|e| exception(e.className(), e))?;
    RecalibrationReport::gatherReportsIntoOneFile(inputs, output)?;
    println!("Tool returned:\n0");
    Ok(())
}

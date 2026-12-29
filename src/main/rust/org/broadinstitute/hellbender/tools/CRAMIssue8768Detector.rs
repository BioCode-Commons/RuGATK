//! GATK 4.7.0.0 CRAMIssue8768Detector, local files.
#![allow(non_snake_case)]
use crate::{
    cram_issue8768_analyzer::CRAMIssue8768Analyzer,
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const DEFAULT_MISMATCH_RATE_THRESHOLD: f64 = 0.05;
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).required().taggable(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("output-tsv", "output-tsv", false, false).taggable(),
    Spec::new("reference", "R", false, false).required().taggable(),
    Spec::new(
        "mismatch-rate-threshold",
        "mismatch-rate-threshold",
        false,
        false,
    ),
    Spec::new("verbose", "verbose", true, false),
    Spec::new("echo-to-stdout", "echo-to-stdout", true, false),
];

fn bind(args: &ParsedArguments<'_>) -> HtsResult<f64> {
    Ok(match args.get("mismatch-rate-threshold") {
        None => DEFAULT_MISMATCH_RATE_THRESHOLD,
        Some("null") => return Err(Failure(1,
            "Illegal argument value: Argument 'mismatch-rate-threshold/mismatch-rate-threshold' is not a nullable argument type.".into())),
        Some(s) => parseDouble(&JStr::from(s)).map_err(|_| Failure(1,format!(
            "Argument mismatch-rate-threshold has a bad value: {s}. Failure constructing 'Double' from the string '{s}'.")))?,
    })
}

fn doWork(args: &ParsedArguments<'_>, threshold: f64) -> HtsResult<i32> {
    let input = GATKPath::fromArguments(args, "input")?;
    let mut analyzer = CRAMIssue8768Analyzer::new(
        input.as_ref(),
        GATKPath::fromArguments(args, "output")?,
        GATKPath::fromArguments(args, "output-tsv")?,
        GATKPath::fromArguments(args, "reference")?,
        threshold,
        args.get("verbose") == Some("true"),
        args.get("echo-to-stdout") == Some("true"),
    )?;
    let result = analyzer.doAnalysis();
    analyzer.close()?;
    result?;
    Ok(analyzer.getRetCode())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    crate::command_line_program_native::runFileCommandWithSetup(
        args,
        OPTIONS,
        crate::main_program::ToolUsage::CRAMIssue8768Detector,
        Some(("CRAMIssue8768Detector", crate::tool_status::ToolStatus::Experimental)),
        bind,
        |args, threshold| {
            let code = doWork(args, threshold)?;
            println!("Tool returned:\n{code}");
            Ok(())
        },
    )
}

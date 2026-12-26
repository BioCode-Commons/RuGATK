//! GATK 4.7.0.0 CRAMIssue8768Detector, local files.
#![allow(non_snake_case)]
use crate::{
    cram_issue8768_analyzer::CRAMIssue8768Analyzer,
    failure::{Failure, HtsResult},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const DEFAULT_MISMATCH_RATE_THRESHOLD: f64 = 0.05;
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("output-tsv", "output-tsv", false, false),
    Spec::new("reference", "R", false, false).required(),
    Spec::new(
        "mismatch-rate-threshold",
        "mismatch-rate-threshold",
        false,
        false,
    ),
    Spec::new("verbose", "verbose", true, false),
    Spec::new("echo-to-stdout", "echo-to-stdout", true, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

fn doWork(args: &ParsedArguments<'_>) -> HtsResult<i32> {
    let threshold=match args.get("mismatch-rate-threshold") {
        None=>DEFAULT_MISMATCH_RATE_THRESHOLD,
        Some(s)=>parseDouble(&JStr::from(s)).map_err(|_|Failure(1,format!(
            "Argument mismatch-rate-threshold has a bad value: {s}. Failure constructing 'Double' from the string '{s}'.")))?,
    };
    let mut analyzer = CRAMIssue8768Analyzer::new(
        args.get("input").unwrap(),
        args.get("output").unwrap(),
        args.get("output-tsv"),
        args.get("reference").unwrap(),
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
    let run = || -> HtsResult<i32> {
        let tokens = args
            .iter()
            .map(|s| {
                s.as_ref()
                    .to_str()
                    .map(str::to_owned)
                    .ok_or("Invalid UTF-8 argument")
            })
            .collect::<Result<Vec<_>, _>>()?;
        let parsed = CommandLineArgumentParser::new(OPTIONS)
            .parseArguments(&tokens)
            .map_err(|e| Failure(1, e.to_string()))?;
        crate::command_line_program_native::checkTempDir(parsed.get("tmp-dir"))?;
        doWork(&parsed)
    };
    match run() {
        Ok(code) => {
            println!("Tool returned:\n{code}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            if matches!(e.0, 1 | 2) {
                let rule =
                    "***********************************************************************";
                eprintln!("{rule}\n\nA USER ERROR has occurred: {e}\n\n{rule}");
                eprintln!("Set the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
            } else {
                eprintln!("{e}");
            }
            ExitCode::from(e.0)
        }
    }
}

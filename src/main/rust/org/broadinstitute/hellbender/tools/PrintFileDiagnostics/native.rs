//! PrintFileDiagnostics.java. Local BAI, CRAI and CRAM metadata only.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, queryname_sam::exception};
use ruhtsjdk::htsjdk::{io::{HtsPath, IOPath}, samtools::util::FormatUtil};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

#[path = "../filediagnostics/HTSAnalyzer/native.rs"]
mod hts_analyzer;
#[path = "../filediagnostics/HTSAnalyzerFactory/native.rs"]
mod hts_analyzer_factory;
#[path = "../filediagnostics/BAIAnalyzer/native.rs"]
mod bai_analyzer;
#[path = "../filediagnostics/CRAIAnalyzer/native.rs"]
mod crai_analyzer;
#[path = "../filediagnostics/CRAMAnalyzer/native.rs"]
mod cram_analyzer;

const RUNTIME: &str = "java.lang.RuntimeException";
const IO: &str = "htsjdk.samtools.util.RuntimeIOException";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("count-limit", "count-limit", false, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let limit = match args.get("count-limit") {
        None => 1000,
        Some(value) => FormatUtil::new().parseLong(value).map_err(|_| Failure(1, format!(
            "Argument count-limit has a bad value: {value}. Failure constructing 'Long' from the string '{value}'."
        )))?,
    };
    let input = HtsPath::new(args.get("input").unwrap()).map_err(|e| exception(RUNTIME, e))?;
    let output = HtsPath::new(args.get("output").unwrap()).map_err(|e| exception(RUNTIME, e))?;
    hts_analyzer_factory::getFileAnalyzer(&input, limit)?.analyze(&input, &output)?;
    println!("Tool returned:\n0");
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let run = || -> HtsResult<()> {
        let tokens = args.iter().map(|a| {
            a.as_ref().to_str().map(str::to_owned).ok_or("Invalid UTF-8 argument")
        }).collect::<Result<Vec<_>, _>>()?;
        let parsed = CommandLineArgumentParser::new(OPTIONS).parseArguments(&tokens)
            .map_err(|e| Failure(1, e.to_string()))?;
        crate::command_line_program_native::checkTempDir(parsed.get("tmp-dir"))?;
        doWork(&parsed)
    };
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            if matches!(e.0, 1 | 2) {
                let rule = "***********************************************************************";
                eprintln!("{rule}\n\nA USER ERROR has occurred: {e}\n\n{rule}");
                eprintln!("Set the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
            } else { eprintln!("{e}"); }
            ExitCode::from(e.0)
        }
    }
}

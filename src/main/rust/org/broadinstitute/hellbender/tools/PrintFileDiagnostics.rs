//! PrintFileDiagnostics.java. Local BAI, CRAI and CRAM metadata only.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, gatk_path::GATKPath, queryname_sam::exception};
use ruhtsjdk::htsjdk::{io::{HtsPath, IOPath}, samtools::util::FormatUtil};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

#[path = "filediagnostics/HTSAnalyzer.rs"]
mod hts_analyzer;
#[path = "filediagnostics/HTSAnalyzerFactory.rs"]
mod hts_analyzer_factory;
#[path = "filediagnostics/BAIAnalyzer.rs"]
mod bai_analyzer;
#[path = "filediagnostics/CRAIAnalyzer.rs"]
mod crai_analyzer;
#[path = "filediagnostics/CRAMAnalyzer.rs"]
mod cram_analyzer;

const RUNTIME: &str = "java.lang.RuntimeException";
const IO: &str = "htsjdk.samtools.util.RuntimeIOException";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).required().taggable(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("count-limit", "count-limit", false, false),
];

fn bind(args: &ParsedArguments<'_>) -> HtsResult<i64> {
    Ok(match args.get("count-limit") {
        None => 1000,
        Some("null") => return Err(Failure(1,
            "Illegal argument value: Argument 'count-limit/count-limit' is not a nullable argument type.".into())),
        Some(value) => FormatUtil::new().parseLong(value).map_err(|_| Failure(1, format!(
            "Argument count-limit has a bad value: {value}. Failure constructing 'Long' from the string '{value}'."
        )))?,
    })
}

fn doWork(args: &ParsedArguments<'_>, limit: i64) -> HtsResult<()> {
    let input = GATKPath::fromArguments(args, "input")?;
    let output = GATKPath::fromArguments(args, "output")?;
    // The factory prints inputPath.getRawInputString() before it inspects
    // the extension. Each analyzer accesses the output at a different time.
    let input = input.ok_or_else(|| exception(
        "java.lang.NullPointerException",
        r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getRawInputString()" because "inputPath" is null"#,
    ))?;
    hts_analyzer_factory::getFileAnalyzer(input.asHtsPath(), limit)?
        .analyze(&input, output.as_ref())?;
    println!("Tool returned:\n0");
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    crate::command_line_program_native::runFileCommandWithSetup(
        args,
        OPTIONS,
        crate::main_program::ToolUsage::PrintFileDiagnostics,
        Some(("PrintFileDiagnostics", crate::tool_status::ToolStatus::Experimental)),
        bind,
        doWork,
    )
}

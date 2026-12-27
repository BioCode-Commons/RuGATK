//! AnalyzeCovariates CSV and optional PDF generation from standard GATK BQSR reports.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::run_cli_with_level,
    r_script_executor::RScriptExecutor,
    recalibration_report::{CovariateReport, RecalibrationReport},
    train_variant_annotations_model::TemporaryFiles,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsString, path::{Path, PathBuf}, process::ExitCode};

const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new("before-report-file", "before", false, false),
    Spec::new("after-report-file", "after", false, false),
    Spec::new("ignore-last-modification-times", "", true, false),
    Spec::new("plots-report-file", "plots", false, false),
    Spec::new("intermediate-csv-file", "csv", false, false),
    Spec::new("bqsr-recal-file", "bqsr", false, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    run_cli_with_level(argv, ARGUMENTS, crate::gkl_bgzf::Level::Launcher, doWork)
}
fn bad(name: &str, message: String) -> Failure {
    Failure(1, format!("Argument {name} has a bad value: {message}"))
}
fn checkInputReportFile(name: &str, raw: &str) -> HtsResult<()> {
    let path = Path::new(raw);
    let reason = if !path.exists() {
        "does not exist or is unreachable"
    } else if !path.is_file() {
        "is not a regular file"
    } else if IOUtil::assertFileIsReadable(path).is_err() {
        "cannot be read"
    } else {
        return Ok(());
    };
    Err(bad(name, format!("input report '{raw}' {reason}")))
}
fn checkOutputFile(name: &str, raw: &str) -> HtsResult<()> {
    let path = Path::new(raw);
    if path.exists() && !path.is_file() {
        return Err(bad(
            name,
            format!("the output file location '{raw}' exists as not a file"),
        ));
    }
    let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) else {
        return Ok(());
    };
    let reason = if !parent.exists() {
        "does not exists or is unreachable"
    } else if !parent.is_dir() {
        "is not a directory"
    } else if IOUtil::assertDirectoryIsWritable(parent).is_err() {
        "cannot be written"
    } else {
        return Ok(());
    };
    Err(bad(
        name,
        format!(
            "the output file parent directory '{}' {reason}",
            parent.display()
        ),
    ))
}
fn checkInputReportFileLMT(args: &ParsedArguments) {
    if args.get("ignore-last-modification-times") == Some("true")
        || matches!(args.get("verbosity"), Some("ERROR" | "OFF"))
    {
        return;
    }
    let modified = |name: &str| Path::new(args.get(name)?).metadata().ok()?.modified().ok();
    if let (Some(before), Some(after)) = (
        modified("before-report-file"),
        modified("after-report-file"),
    ) {
        if before > after {
            eprintln!("WARNING: Last modification timestamp for 'Before' and 'After'recalibration reports are in the wrong order. Perhaps, have they been swapped?");
        }
    }
}
fn checkReportConsistency(reports: &[(&str, CovariateReport)]) -> HtsResult<()> {
    let (example, rest) = reports.split_first().ok_or("no reports")?;
    for (role, other) in rest {
        let diffs = example
            .1
            .arguments
            .compareReportArguments(&other.arguments, example.0, role);
        if !diffs.is_empty() {
            return Err(user(format!("There are differences in relevant arguments of two or more input recalibration reports. Please make sure they have been created using the same recalibration parameters. {}",diffs.join("// "))));
        }
    }
    Ok(())
}
fn resolveCsvFile(csv: Option<&str>, tmp: Option<&Path>) -> HtsResult<(PathBuf, Option<TemporaryFiles>)> {
    if let Some(path) = csv {
        return Ok((path.into(), None));
    }
    let mut files = TemporaryFiles::create(tmp)?;
    Ok((files.path("AnalyzeCovariates", ".csv"), Some(files)))
}

fn doWork(args: &ParsedArguments) -> HtsResult<()> {
    let mut files = Vec::new();
    for (role, short, long) in [
        ("BQSR", "BQSR", "bqsr-recal-file"),
        ("Before", "before", "before-report-file"),
        ("After", "after", "after-report-file"),
    ] {
        if let Some(path) = args.get(long) {
            checkInputReportFile(short, path)?;
            files.push((role, path));
        }
    }
    if files.is_empty() {
        return Err(user("you must provide at least one recalibration report file (arguments -bqsr, -before or -after"));
    }
    let plots = args.get("plots-report-file");
    let csv = args.get("intermediate-csv-file");
    if let Some(path) = plots {
        checkOutputFile("plots", path)?;
        crate::script_executor::ScriptExecutor::checkIfRunningInGatkLiteDocker(
            "Generating a PDF file requires R, which is not available in the GATK Lite Docker image.",
        ).map_err(RScriptExecutor::messageOnly)?;
    }
    if let Some(path) = csv {
        checkOutputFile("csv", path)?;
    }
    checkInputReportFileLMT(args);
    if plots.is_none() && csv.is_none() {
        return Err(user("you need to request at least one output: the intermediate csv file (-csv FILE) or the final plot file (-plots FILE)."));
    }
    let exampleReportFile = Path::new(files[0].1);
    let reports = files
        .into_iter()
        .map(|(role, path)| Ok((role, RecalibrationReport::forCovariates(path)?)))
        .collect::<HtsResult<Vec<_>>>()?;
    checkReportConsistency(&reports)?;
    let tmp = args.get("tmp-dir").map(Path::new);
    let (csv, _temporary) = resolveCsvFile(csv, tmp)?;
    let file = std::fs::File::create(&csv).map_err(|e| {
        user(format!(
            "There is a problem creating the intermediary Csv file '{}': {e}", csv.display()
        ))
    })?;
    crate::recal_utils::generateCsv(&mut std::io::BufWriter::new(file), &reports)?;
    if let Some(plotsFile) = plots {
        crate::recal_utils::generatePlots(&csv, exampleReportFile, Path::new(plotsFile), tmp)?;
    }
    println!("Tool returned:\nOptional.empty");
    Ok(())
}

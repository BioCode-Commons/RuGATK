//! GatherNormalArtifactData.java. Preserve input order and duplicates.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    normal_artifact_record_native::{NormalArtifactRecord, NormalArtifactWriter},
    queryname_sam::run_cli,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, true).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let mut writer = NormalArtifactWriter::new(Path::new(args.get("output").unwrap()))?;
    let result = args.values("input").iter().try_for_each(|name| {
        writer.writeAllRecords(&NormalArtifactRecord::readFromFile(Path::new(name))?)
    });
    result.and(writer.close())?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, doWork)
}

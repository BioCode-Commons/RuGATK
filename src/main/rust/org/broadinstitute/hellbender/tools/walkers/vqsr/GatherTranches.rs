//! GatherTranches.java, using local GATK paths and version 6 scatter files.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{exception, run_cli},
    tranche::native::tranchesString,
    truth_sensitivity_tranche::TruthSensitivityTranche,
    variant_recalibrator_argument_collection::Mode,
    variant_walker::native::user,
    vqslod_tranche::{native::{mergeAndConvertTranches, readTranches}, Lod},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::IOUtil,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{collections::BTreeMap, ffi::OsStr, io::Write, process::ExitCode};

const LEVELS: &str = "truth-sensitivity-tranche";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, true).required().taggable(),
    Spec::new(LEVELS, "tranche", false, true),
    Spec::new("mode", "mode", false, false).required(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false).taggable(),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    // Collection warnings precede CommandLineProgram's log level change.
    for warning in &args.warnings {
        eprintln!("WARN  NamedArgumentDefinition - {warning}");
    }
    let raw = args.get("mode").unwrap();
    let mode = Mode::valueOf(raw).ok_or_else(|| Failure(1, format!(
        "Argument mode has a bad value: {raw}. '{raw}' is not a valid value for Mode. Allowed values are Possible values: {{SNP, INDEL, BOTH}} "
    )))?;
    let mut levels = if !args.has(LEVELS) {
        vec![100.0, 99.9, 99.0, 90.0]
    } else {
        args.values(LEVELS).iter().map(|s| {
            double::parseDouble(&JStr::from(s.as_str())).map_err(|_| Failure(1, format!(
                "Argument truth-sensitivity-tranche has a bad value: {s}. Failure constructing 'Double' from the string '{s}'."
            )))
        }).collect::<HtsResult<Vec<_>>>()?
    };
    crate::command_line_program_native::withVerbosity(args.get("verbosity"), || {
        let mut inputs = Vec::new();
        for name in args.values("input") {
            let input = HtsPath::new(name).map_err(user)?;
            IOUtil::assertFileIsReadable(input.toPath().map_err(user)?)
                .map_err(|e| exception(e.className(), e))?;
            inputs.push(input);
        }
        let output = HtsPath::new(args.get("output").unwrap()).map_err(user)?;
        let mut out = output.getOutputStream().map_err(|_| exception("java.lang.RuntimeException",
            format!("Could not open output stream for {} (as URI {})",
                output.getRawInputString(), output.getURI())))?;
        let mut scatteredTranches = BTreeMap::new();
        for input in inputs {
            for current in readTranches(input.toPath().map_err(user)?, input.getRawInputString())? {
                scatteredTranches.entry(Lod(current.minVQSLod)).or_insert_with(Vec::new).push(current);
            }
        }
        // PrintStream suppresses IOExceptions. The header is emitted even
        // when the choice of tranches subsequently raises an exception.
        let _ = out.write_all(TruthSensitivityTranche::printHeader().as_bytes());
        let mut rows = mergeAndConvertTranches(&scatteredTranches, &mut levels)?;
        let _ = out.write_all(tranchesString(&mut rows, mode).as_bytes());
        let _ = out.flush();
        Ok(())
    })?;
    println!("Tool returned:\n0");
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, doWork)
}

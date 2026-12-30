//! Ramped caller overrides used by assembly traversal and checkpoint setup.
//! The common HC engine and its inputs are initialized before buildRamps.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    ramped_haplotype_caller_argument_collection::RampedHaplotypeCallerArgumentCollection,
    ramped_haplotype_caller_engine::RampedHaplotypeCallerEngine,
};
use std::path::Path;

pub fn nonRandomDownsamplingMode() -> bool {
    true
}

pub fn buildHaplotypeCallerEngine(
    rpArgs: &RampedHaplotypeCallerArgumentCollection,
    tmpDir: &Path,
) -> HtsResult<RampedHaplotypeCallerEngine> {
    RampedHaplotypeCallerEngine::buildRamps(rpArgs, tmpDir)
}

use crate::{
    failure::Failure,
    ramped_haplotype_caller_argument_collection::{
        OffRampTypeEnum as Off, OnRampTypeEnum as On, OFF_RAMP_FILE, OFF_RAMP_TYPE,
        ON_RAMP_FILE, ON_RAMP_TYPE, RAMPS_DEBUG_POST_ASSEMBLER_ON_LONG_NAME,
        RAMPS_DEBUG_READS_LONG_NAME,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec, ParsedArguments,
};

pub(crate) fn run_cli_os(args: &[std::ffi::OsString]) -> std::process::ExitCode {
    crate::haplotype_caller_engine_native::run_ramped_cli_os(args)
}

pub(crate) fn checkpoint_specs() -> [ArgumentSpec<'static>; 6] {
    [
        ArgumentSpec::new(OFF_RAMP_TYPE, "", false, false),
        ArgumentSpec::new(OFF_RAMP_FILE, "", false, false),
        ArgumentSpec::new(ON_RAMP_TYPE, "", false, false),
        ArgumentSpec::new(ON_RAMP_FILE, "", false, false),
        ArgumentSpec::new(RAMPS_DEBUG_READS_LONG_NAME, "", false, false),
        ArgumentSpec::new(RAMPS_DEBUG_POST_ASSEMBLER_ON_LONG_NAME, "", true, false),
    ]
}

/// Bind checkpoint modes before opening any input, output or archive.
/// Reject modes whose region state cannot be restored by the file driver.
pub(crate) fn bind(args: &ParsedArguments<'_>) -> HtsResult<RampedHaplotypeCallerArgumentCollection> {
    let error = |name: &str, value: &str| {
        Failure(1, format!("Argument {name} has a bad value: {value}"))
    };
    let off = match args.get(OFF_RAMP_TYPE) {
        None => None,
        Some("NONE") => Some(Off::NONE),
        Some("PRE_ASSEMBLER_OFF") => Some(Off::PRE_ASSEMBLER_OFF),
        Some(value @ ("POST_ASSEMBLER_OFF" | "PRE_FILTER_OFF")) => {
            return Err(Failure(69, format!("RampedHaplotypeCaller cannot write a {value} checkpoint.")));
        }
        Some(value) => return Err(error(OFF_RAMP_TYPE, value)),
    };
    let on = match args.get(ON_RAMP_TYPE) {
        None => None,
        Some("NONE") => Some(On::NONE),
        Some(value @ ("POST_ASSEMBLER_ON" | "POST_FILTER_ON")) => {
            return Err(Failure(69, format!("RampedHaplotypeCaller cannot restore a {value} checkpoint.")));
        }
        Some(value) => return Err(error(ON_RAMP_TYPE, value)),
    };
    if args.get(RAMPS_DEBUG_POST_ASSEMBLER_ON_LONG_NAME) == Some("true") {
        return Err(Failure(69, "Post-assembly checkpoint debugging is unavailable.".into()));
    }
    let file = |name| args.get(name).filter(|s| *s != "null").map(std::path::PathBuf::from);
    let options = RampedHaplotypeCallerArgumentCollection {
        offRampType: off,
        onRampType: on,
        offRampFile: file(OFF_RAMP_FILE),
        onRampFile: file(ON_RAMP_FILE),
        rampsDebugReads: args.get(RAMPS_DEBUG_READS_LONG_NAME).map(str::to_owned),
        rampsDebugPostAssemblerOn: false,
    };
    if off == Some(Off::PRE_ASSEMBLER_OFF) {
        if let Some(path) = options.offRampFile.as_deref() {
            // Creating a checkpoint must never truncate a caller input or its VCF.
            let resolve = |p: &Path| {
                p.canonicalize().or_else(|_| std::path::absolute(p))
                    .map_err(|e| Failure(2, e.to_string()))
            };
            let target = resolve(path)?;
            for key in ["input", "output", "reference", "assembly-region-out", "alleles", "dbsnp", "comparison"] {
                for other in args.values(key) {
                    if resolve(Path::new(other))? == target {
                        return Err(Failure(1, format!("The checkpoint file conflicts with --{key}.")));
                    }
                }
            }
        }
    }
    Ok(options)
}

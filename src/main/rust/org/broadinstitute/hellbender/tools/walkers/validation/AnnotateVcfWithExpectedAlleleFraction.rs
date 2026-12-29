//! AnnotateVcfWithExpectedAlleleFraction from GATK 4.7.0.0.
use std::process::ExitCode;

pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("AnnotateVcfWithExpectedAlleleFraction", args, crate::annotate_expected_allele_fraction_native::run_os)
}

//! Command-line comparison of two interval lists, following GATK 4.7.0.0.
use std::process::ExitCode;

pub fn run_cli(args: &[String]) -> ExitCode {
    crate::compare_interval_lists_native::run_os(args)
}

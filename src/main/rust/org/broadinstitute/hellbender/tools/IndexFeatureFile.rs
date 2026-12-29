//! IndexFeatureFile from GATK 4.7.0.0. Both backends use their IndexFactory
//! directly and accept the same single-tool worker arguments.
#![allow(non_snake_case)]
use std::process::ExitCode;
#[path = "IndexFeatureFile/native.rs"]
mod jvm_free;
pub use jvm_free::run_cli_os;
pub fn run_cli(args: &[String]) -> ExitCode {
    run_cli_os(args)
}

// Keep the dedicated JNI worker available in the compatibility build,
// including when both backends are compiled into the same package.
pub fn worker_os(args: &[std::ffi::OsString]) -> ExitCode {
    run_cli_os(args)
}

pub fn worker(args: &[String]) -> ExitCode {
    run_cli_os(args)
}

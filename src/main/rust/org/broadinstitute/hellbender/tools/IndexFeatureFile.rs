//! IndexFeatureFile.java and the standalone feature-index worker share one entry.
#![allow(non_snake_case)]
use std::process::ExitCode;
#[path = "IndexFeatureFile/native.rs"]
mod native;
pub use native::run_cli_os;
pub fn run_cli(args: &[String]) -> ExitCode {
    run_cli_os(args)
}

pub fn worker_os(args: &[std::ffi::OsString]) -> ExitCode {
    run_cli_os(args)
}

pub use run_cli as worker;

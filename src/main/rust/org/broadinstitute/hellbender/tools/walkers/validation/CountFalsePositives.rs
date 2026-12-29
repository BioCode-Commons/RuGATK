//! Count PASS variants and report false-positive rates per megabase of target territory.
use std::process::ExitCode;

pub fn run_cli(args: &[String]) -> ExitCode {
    run_cli_os(args)
}

#[path = "CountFalsePositives/native.rs"]
mod jvm_free;
pub use jvm_free::run_cli_os;

#[path = "FalsePositiveRecord.rs"]
mod false_positive_record;

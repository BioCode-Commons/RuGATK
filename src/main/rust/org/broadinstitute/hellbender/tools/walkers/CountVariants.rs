//! CountVariants.apply and onTraversalSuccess from GATK 4.7.0.0.
use std::process::ExitCode;

#[path = "CountVariants/native.rs"]
mod jvm_free;
pub use jvm_free::{run, run_cli_os};

pub fn run_cli(args: &[String]) -> ExitCode {
    run_cli_os(args)
}

//! Read command worker for Rust clients built without JVM invocation support.
use std::process::ExitCode;
fn main() -> ExitCode {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let Some((tool, args)) = args.split_first() else {
        return ExitCode::FAILURE;
    };
    gatk_rs::run_read_cli(tool, args)
}

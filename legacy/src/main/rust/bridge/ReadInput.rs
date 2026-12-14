//! Read command worker for Rust clients built without JVM invocation support.
use std::process::ExitCode;
fn main() -> ExitCode {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let Some((tool, args)) = args.split_first() else {
        return ExitCode::FAILURE;
    };
    let status = gatk_rs::run_read_cli(tool, args);
    // The fallback worker owns its VM and has returned from its only command.
    unsafe { gatk_rs::main_program::finish_cli(status) }
}

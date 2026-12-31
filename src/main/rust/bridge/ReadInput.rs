//! Read command worker for clients built without an in-process read backend.
use std::process::ExitCode;

fn main() -> ExitCode {
    let mut argv = gatk_rs::main_program::command_line_arguments();
    let Some(tool) = argv.next() else {
        return ExitCode::FAILURE;
    };
    let Some(tool) = tool.to_str() else {
        eprintln!("Unknown native tool");
        return ExitCode::FAILURE;
    };
    gatk_rs::run_read_cli_os(tool, &argv.collect::<Vec<_>>())
}

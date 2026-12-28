//! Read command worker for clients built without an in-process read backend.
use std::process::ExitCode;

#[cfg(feature = "jvm-free")]
fn main() -> ExitCode {
    let mut argv = std::env::args_os().skip(1);
    let Some(tool) = argv.next() else {
        return ExitCode::FAILURE;
    };
    let Some(tool) = tool.to_str() else {
        eprintln!("Unknown native tool");
        return ExitCode::FAILURE;
    };
    gatk_rs::run_read_cli_os(tool, &argv.collect::<Vec<_>>())
}

#[cfg(feature = "htsjdk-jni")]
fn main() -> ExitCode {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let Some((tool, args)) = args.split_first() else {
        return ExitCode::FAILURE;
    };
    let status = gatk_rs::run_read_cli(tool, args);
    // The fallback worker owns its VM and has returned from its only command.
    unsafe { gatk_rs::main_program::finish_cli(status) }
}

// With only the worker build gate enabled, run_read_cli delegates to
// gatk-read-input. Calling it here would recursively spawn this executable.
#[cfg(not(any(feature = "jvm-free", feature = "htsjdk-jni")))]
fn main() -> ExitCode {
    eprintln!("gatk-read-input requires the jvm-free or htsjdk-jni feature");
    ExitCode::from(69)
}

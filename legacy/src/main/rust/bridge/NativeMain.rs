fn main() -> std::process::ExitCode {
    let status = gatk_rs::main_program::mainEntry();
    // This executable has returned from its only command.
    unsafe { gatk_rs::main_program::finish_cli(status) }
}

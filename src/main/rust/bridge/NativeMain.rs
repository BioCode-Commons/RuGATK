fn main() -> std::process::ExitCode {
    // Match both launchers on direct invocation. The retired launcher passed
    // its own heap flags here, which can still affect Picard's record limit.
    // SAFETY: This is the single-threaded binary entry point, before dispatch
    // or worker creation. Never mutate an embedding caller's environment.
    unsafe { std::env::remove_var("RUGATK_LAUNCHER_JVM_OPTIONS") };
    gatk_rs::main_program::mainEntry()
}

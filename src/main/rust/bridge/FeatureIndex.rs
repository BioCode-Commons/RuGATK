//! Use the same argument decoding as the native command dispatcher.
fn main() -> std::process::ExitCode {
    gatk_rs::index_feature_file::worker_os(&gatk_rs::main_program::command_line_arguments().collect::<Vec<_>>())
}

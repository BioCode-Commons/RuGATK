// Unlike the multiplexed readers, this worker receives just the tool's
// arguments. Preserve the OS strings through argument-file processing.
fn main() -> std::process::ExitCode {
    gatk_rs::index_feature_file::worker_os(&std::env::args_os().skip(1).collect::<Vec<_>>())
}

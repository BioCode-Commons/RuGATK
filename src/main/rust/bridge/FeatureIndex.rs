// Unlike the multiplexed readers, this worker receives just the tool's
// arguments. Preserve the OS strings through argument-file processing.
#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
fn main() -> std::process::ExitCode {
    gatk_rs::index_feature_file::worker_os(&std::env::args_os().skip(1).collect::<Vec<_>>())
}

#[cfg(not(any(feature = "jvm-free", feature = "htsjdk-jni")))]
fn main() -> std::process::ExitCode {
    eprintln!("gatk-feature-index requires the jvm-free or htsjdk-jni feature");
    std::process::ExitCode::from(69)
}

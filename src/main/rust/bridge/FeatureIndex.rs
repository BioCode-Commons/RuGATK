fn main() -> std::process::ExitCode {
    gatk_rs::index_feature_file::worker(&std::env::args().skip(1).collect::<Vec<_>>())
}

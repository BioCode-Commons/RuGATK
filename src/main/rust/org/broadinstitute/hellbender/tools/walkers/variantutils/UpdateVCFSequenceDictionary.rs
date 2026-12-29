//! GATK UpdateVCFSequenceDictionary over original HTSJDK variant records and writers.
use std::process::ExitCode;
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("UpdateVCFSequenceDictionary", args, crate::update_vcf_sequence_dictionary_native::run_os)
}

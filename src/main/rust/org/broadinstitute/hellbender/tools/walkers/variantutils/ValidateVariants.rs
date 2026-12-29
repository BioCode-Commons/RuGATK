//! GATK 4.7.0.0 ValidateVariants VCF and GVCF traversal.
use std::process::ExitCode;

pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("ValidateVariants", args, crate::validate_variants_native::run_os)
}

//! Project selected GATK site and genotype fields from decoded HTSJDK records.
use std::process::ExitCode;

pub fn run(args: &[String]) -> Result<(), String> {
    let result = crate::variants_to_table_native::run(args);
    let code = result.as_ref().err().map(|failure| failure.0);
    let _ = crate::variant_walker::native::report(result);
    match code {
        None | Some(0) => Ok(()),
        Some(status) => Err(format!("VariantsToTable exited with exit status: {status}")),
    }
}

pub fn run_cli(args: &[String]) -> ExitCode {
    crate::variant_walker::native::report(crate::variants_to_table_native::run(args))
}

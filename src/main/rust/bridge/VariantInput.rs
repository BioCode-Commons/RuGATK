//! Stream variant records or run a supported local command.
#[path = "variant_records.rs"]
mod variant_records;
use std::{env, process::ExitCode};

fn main() -> ExitCode {
    let mut args = env::args_os().skip(1);
    let Some(mode) = args.next() else { return ExitCode::FAILURE };
    if mode == "records" {
        return match variant_records::run(args.collect()) {
            Ok(()) => ExitCode::SUCCESS,
            Err(message) => {
                eprintln!("{message}");
                ExitCode::FAILURE
            }
        };
    }
    #[cfg(feature = "gkl-bgzf")]
    if mode == "ReblockGVCF" {
        return gatk_rs::main_program::mainEntry();
    }
    if mode == "GenomicsDBImport" || mode == "GenotypeGVCFs" {
        return gatk_rs::main_program::mainEntry();
    }
    eprintln!("{} is not available in the JVM-free variant worker", mode.to_string_lossy());
    ExitCode::from(69)
}

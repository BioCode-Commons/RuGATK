//! Host the original HTSJDK variant reader in a JVM isolated from other library callers.
mod reference_jvm;
mod variant_records;
use std::{env, process::ExitCode};

fn main() -> ExitCode {
    let args: Vec<_> = env::args().skip(1).collect();
    let Some((mode, args)) = args.split_first() else {
        return ExitCode::FAILURE;
    };
    let result = match mode.as_str() {
        "CountVariants" => {
            reference_jvm::with_jvm(|env| Ok(gatk_rs::count_variants::run_worker(env, args)))
        }
        "VariantsToTable" => {
            reference_jvm::with_jvm(|env| Ok(gatk_rs::variants_to_table::run_worker(env, args)))
        }
        "records" => variant_records::run(args).map(|()| ExitCode::SUCCESS),
        _ => Err(format!("Unknown variant reader operation: {mode}")),
    };
    match result {
        Ok(code) => code,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}

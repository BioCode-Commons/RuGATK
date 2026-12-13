//! Host the original HTSJDK variant reader in a JVM isolated from other library callers.
#[allow(dead_code)] // Other HTSJDK workers also use the shared nio_path helper.
mod reference_jvm;
use std::{env, process::ExitCode};

fn main() -> ExitCode {
    let args: Vec<_> = env::args().skip(1).collect();
    let Some((mode, args)) = args.split_first() else {
        return ExitCode::FAILURE;
    };
    let result = reference_jvm::with_jvm(|env| match mode.as_str() {
        "CountVariants" => Ok(gatk_rs::count_variants::run_worker(env, args)),
        _ => Err(format!("Unknown variant reader operation: {mode}")),
    });
    match result {
        Ok(code) => code,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}

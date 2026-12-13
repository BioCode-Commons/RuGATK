//! Host the original HTSJDK variant reader in a JVM isolated from other library callers.
mod reference_jvm;
mod variant_records;
use std::{env, process::ExitCode};

fn main() -> ExitCode {
    let args: Vec<_> = env::args_os().skip(1).collect();
    let Some((mode, args)) = args.split_first() else {
        return ExitCode::FAILURE;
    };
    let Some(mode) = mode.to_str() else {
        return ExitCode::FAILURE;
    };
    let result = match mode {
        "ValidateVariants" => {
            let mut lock = [
                reference_jvm::RELEASE_LOCK,
                include_str!("header-release.sha256"),
                include_str!("feature-release.sha256"),
                include_str!("cloud-release.sha256"),
                include_str!("variant-usage.sha256"),
            ]
            .concat();
            // Values from argument files may name a GenomicsDB workspace indirectly.
            if args.iter().any(|raw| {
                let s = raw.to_string_lossy();
                s.contains("gendb")
                    || s.starts_with('@')
                    || s.trim_start_matches('-').starts_with("argument")
            }) {
                lock.push_str(include_str!("genomicsdb-release.sha256"));
            }
            reference_jvm::with_tool_dependencies(&lock, false, |env| {
                Ok(gatk_rs::validate_variants::run_worker_os(env, args))
            })
        }
        "CountVariants" | "CountFalsePositives" => {
            let mut lock = [
                reference_jvm::RELEASE_LOCK,
                include_str!("header-release.sha256"),
                include_str!("cloud-release.sha256"),
                include_str!("variant-usage.sha256"),
            ]
            .concat();
            if mode == "CountFalsePositives" {
                lock.push_str(include_str!("opencsv-release.sha256"));
            }
            reference_jvm::with_tool_dependencies(&lock, false, |env| {
                Ok(if mode == "CountFalsePositives" {
                    gatk_rs::count_false_positives::run_worker_os(env, args)
                } else {
                    gatk_rs::count_variants::run_worker_os(env, args)
                })
            })
        }
        "VariantsToTable" => {
            let lock = [
                reference_jvm::RELEASE_LOCK,
                include_str!("header-release.sha256"),
                include_str!("cloud-release.sha256"),
                include_str!("variant-usage.sha256"),
            ]
            .concat();
            reference_jvm::with_tool_dependencies(&lock, false, |env| {
                Ok(gatk_rs::variants_to_table::run_worker_os(env, args))
            })
        }
        "records" => {
            let args: Vec<_> = env::args().skip(2).collect();
            variant_records::run(&args).map(|()| ExitCode::SUCCESS)
        }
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

//! Native tool dispatch, corresponding to Main.java in GATK 4.7.0.0.
use std::{env, process::ExitCode};

use gatk_rs::{count_variants, variants_to_table};

/// Version fields from the checksum-locked GATK 4.7.0.0 release manifest.
#[allow(non_snake_case)]
fn printVersionInfo() {
    println!(
        "The Genome Analysis Toolkit (GATK) v4.7.0.0\nHTSJDK Version: 5.0.0\nPicard Version: 3.5.0"
    );
}

fn main() -> ExitCode {
    let argv: Vec<_> = env::args_os().skip(1).collect();
    let (tool, args) = match argv.split_first() {
        Some(parts) => parts,
        None => {
            eprintln!("Usage: gatk-rs <tool> [arguments]\nUse --list to see native tools.");
            return ExitCode::FAILURE;
        }
    };
    let Some(tool) = tool.to_str() else {
        eprintln!("Unknown native tool");
        return ExitCode::FAILURE;
    };
    #[cfg(feature = "htsjdk-jni")]
    if tool == "PrintReadsHeader" {
        return gatk_rs::print_reads_header::run_os(args);
    }
    if !matches!(tool, "-h" | "--help")
        && argv
            .iter()
            .any(|arg| arg == "-version" || arg == "--version")
    {
        printVersionInfo();
        return ExitCode::SUCCESS;
    }
    match tool {
        "CountFalsePositives" => return gatk_rs::count_false_positives::run_cli_os(args),
        "CountVariants" => return count_variants::run_cli_os(args),
        _ => {}
    }
    let args: Vec<_> = env::args().skip(2).collect();
    let args = &args[..];
    let result = match tool {
        "IndexFeatureFile" => return gatk_rs::index_feature_file::run_cli(args),
        "CompareIntervalLists" => return gatk_rs::compare_interval_lists::run_cli(args),
        "FastaReferenceMaker" => return gatk_rs::fasta_reference_maker::run_cli(args),
        "FastaAlternateReferenceMaker" => {
            return gatk_rs::fasta_alternate_reference_maker::run_cli(args)
        }
        "CountBasesInReference" => return gatk_rs::count_bases_in_reference::run_cli(args),
        "CountReads" | "CountBases" | "FlagStat" | "GetSampleName" => {
            return gatk_rs::run_read_cli(tool, args)
        }
        "VariantsToTable" => return variants_to_table::run_cli(args),
        "--list" | "--help" | "-h" if args.is_empty() => {
            println!("CompareIntervalLists\nCountBases\nCountBasesInReference\nCountFalsePositives\nCountReads\nCountVariants\nFastaAlternateReferenceMaker\nFastaReferenceMaker\nFlagStat\nGetSampleName\nIndexFeatureFile{}\nVariantsToTable", if cfg!(feature="htsjdk-jni") {"\nPrintReadsHeader"} else {""});
            Ok(())
        }
        _ => Err(format!("unknown native tool or option: {tool}")),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}

//! Native tool dispatch, corresponding to Main.java in GATK 4.7.0.0.
use std::{env, process::ExitCode};

use gatk_rs::{
    count_bases, count_reads, count_variants, flag_stat, get_sample_name, variants_to_table,
};

fn main() -> ExitCode {
    let argv: Vec<_> = env::args().skip(1).collect();
    let (tool, args) = match argv.split_first() {
        Some(parts) => parts,
        None => {
            eprintln!("Usage: gatk-rs <tool> [arguments]\nUse --list to see native tools.");
            return ExitCode::FAILURE;
        }
    };
    let result = match tool.as_str() {
        "FastaReferenceMaker" => return gatk_rs::fasta_reference_maker::run_cli(args),
        "FastaAlternateReferenceMaker" => {
            return gatk_rs::fasta_alternate_reference_maker::run_cli(args)
        }
        "FlagStat" => flag_stat::run(args),
        "GetSampleName" => get_sample_name::run(args),
        "CountReads" => count_reads::run(args),
        "CountBasesInReference" => return gatk_rs::count_bases_in_reference::run_cli(args),
        "CountBases" => count_bases::run(args),
        "CountVariants" => return count_variants::run_cli(args),
        "VariantsToTable" => variants_to_table::run(args),
        "--list" | "--help" | "-h" if args.is_empty() => {
            println!("CountBases\nCountBasesInReference\nCountReads\nCountVariants\nFastaAlternateReferenceMaker\nFastaReferenceMaker\nFlagStat\nGetSampleName\nVariantsToTable");
            Ok(())
        }
        "--version" if args.is_empty() => {
            println!(
                "RuGATK {} (GATK 4.7.0.0 baseline)",
                env!("CARGO_PKG_VERSION")
            );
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

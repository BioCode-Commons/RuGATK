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
        "SplitCRAM" => {
            let lock = concat!(include_str!("reference-release.sha256"),include_str!("read-release.sha256"),
                include_str!("header-release.sha256"),include_str!("cloud-release.sha256"),include_str!("cram-stream-release.sha256"));
            reference_jvm::with_tool_dependencies(lock,false,|env|Ok(gatk_rs::split_cram::run_worker_os(env,args)))
        }
        "CheckReferenceCompatibility" => {
            let lock = concat!(
                include_str!("reference-release.sha256"),
                include_str!("read-release.sha256"),
                include_str!("header-release.sha256"),
                include_str!("cloud-release.sha256"),
                include_str!("feature-release.sha256"),
                include_str!("opencsv-release.sha256")
            );
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                Ok(gatk_rs::check_reference_compatibility::run_worker_os(env, args))
            })
        }
        "GatherPileupSummaries" | "GatherTranches" | "MergeMutectStats" => {
            let lock = [
                reference_jvm::RELEASE_LOCK,
                include_str!("header-release.sha256"),
                include_str!("cloud-release.sha256"),
                include_str!("variant-usage.sha256"),
                include_str!("opencsv-release.sha256"),
                include_str!("opencsv-reader-release.sha256"),
                include_str!("commons-math3-3.5.sha256"),
            ]
            .concat();
            reference_jvm::with_tool_dependencies(&lock, false, |env| {
                Ok(match mode {
                    "GatherTranches" => gatk_rs::gather_tranches::run_worker_os(env, args),
                    "MergeMutectStats" => gatk_rs::merge_mutect_stats::run_worker_os(env, args),
                    _ => gatk_rs::gather_pileup_summaries::run_worker_os(env, args),
                })
            })
        }
        "SplitIntervals" | "CalculateAverageCombinedAnnotations" | "ValidateVariants" | "UpdateVCFSequenceDictionary" | "RemoveNearbyIndels" | "AnnotateVcfWithExpectedAlleleFraction" | "NuMTFilterTool" | "MTLowHeteroplasmyFilterTool" | "FilterVariantTranches" => {
            let mut lock = [
                reference_jvm::RELEASE_LOCK,
                include_str!("header-release.sha256"),
                include_str!("feature-release.sha256"),
                include_str!("cloud-release.sha256"),
                include_str!("variant-usage.sha256"),
            ]
            .concat();
            if mode == "SplitIntervals" {lock.push_str(include_str!("picard-scatter.sha256"));}
            if mode == "CalculateAverageCombinedAnnotations" { lock.push_str(include_str!("additional-tool-usage.sha256")); }
            if mode == "NuMTFilterTool" { lock.push_str(include_str!("commons-math3-3.5.sha256")); }
            if mode == "AnnotateVcfWithExpectedAlleleFraction" {
                lock.push_str(include_str!("opencsv-release.sha256"));
                lock.push_str(include_str!("opencsv-reader-release.sha256"));
                lock.push_str(include_str!("commons-math3-3.5.sha256"));
            }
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
                Ok(match mode {"SplitIntervals"=>gatk_rs::split_intervals::run_worker_os(env,args),"CalculateAverageCombinedAnnotations"=>gatk_rs::calculate_average_combined_annotations::run_worker_os(env,args),"FilterVariantTranches"=>gatk_rs::filter_variant_tranches::run_worker_os(env,args),"MTLowHeteroplasmyFilterTool"=>gatk_rs::mt_low_heteroplasmy_filter_tool::run_worker_os(env,args),"NuMTFilterTool"=>gatk_rs::numt_filter_tool::run_worker_os(env,args),"AnnotateVcfWithExpectedAlleleFraction"=>gatk_rs::annotate_vcf_with_expected_allele_fraction::run_worker_os(env,args),"ValidateVariants"=>gatk_rs::validate_variants::run_worker_os(env,args),"RemoveNearbyIndels"=>gatk_rs::remove_nearby_indels::run_worker_os(env,args),_=>gatk_rs::update_vcf_sequence_dictionary::run_worker_os(env,args)})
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

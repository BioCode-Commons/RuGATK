//! The native build omits the Java host and its release manifests.
#[cfg(feature = "htsjdk-jni")]
mod reference_jvm;
#[cfg(feature = "htsjdk-jni")]
mod variant_records;
#[cfg(not(feature = "htsjdk-jni"))]
#[path = "variant_records/native.rs"]
mod variant_records;
use std::{env, process::ExitCode};

#[cfg(feature = "htsjdk-jni")]
fn include_genomicsdb(lock: &mut String, args: &[std::ffi::OsString]) {
    // Argument files may also name a GenomicsDB workspace indirectly.
    if args.iter().any(|raw| {
        let s = raw.to_string_lossy();
        s.contains("gendb")
            || s.starts_with('@')
            || s.trim_start_matches('-').starts_with("argument")
    }) {
        lock.push_str(include_str!("genomicsdb-release.sha256"));
    }
}

#[cfg(not(feature = "htsjdk-jni"))]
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
    #[cfg(feature = "jvm-free")]
    if mode == "GenomicsDBImport" || mode == "GenotypeGVCFs" {
        let status = gatk_rs::main_program::mainEntry();
        // Match NativeMain after command-owned resources have been released.
        return unsafe { gatk_rs::main_program::finish_cli(status) };
    }
    eprintln!("{} is not available in the JVM-free variant worker", mode.to_string_lossy());
    ExitCode::from(69)
}

#[cfg(feature = "htsjdk-jni")]
fn main() -> ExitCode {
    let args: Vec<_> = env::args_os().skip(1).collect();
    let Some((mode, args)) = args.split_first() else {
        return ExitCode::FAILURE;
    };
    let Some(mode) = mode.to_str() else {
        return ExitCode::FAILURE;
    };
    let result = match mode {
        "SplitCRAM" | "DumpTabixIndex" | "PrintFileDiagnostics" => {
            let lock = concat!(include_str!("reference-release.sha256"),include_str!("read-release.sha256"),
                include_str!("header-release.sha256"),include_str!("cloud-release.sha256"),include_str!("cram-stream-release.sha256"));
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                Ok(if mode == "PrintFileDiagnostics" {
                    gatk_rs::print_file_diagnostics::run_worker_os(env, args)
                } else if mode == "DumpTabixIndex" {
                    gatk_rs::dump_tabix_index::run_worker_os(env, args)
                } else {
                    gatk_rs::split_cram::run_worker_os(env, args)
                })
            })
        }
        "GetPileupSummaries" => {
            let mut lock = reference_jvm::pinned_jvm::GET_PILEUP_SUMMARIES_COMMAND.to_owned();
            include_genomicsdb(&mut lock, args);
            reference_jvm::with_tool_dependencies(&lock, false, |env| {
                Ok(gatk_rs::get_pileup_summaries_cli::run_worker_os(env, args))
            })
        }
        "CalculateContamination" => {
            let lock = reference_jvm::pinned_jvm::CALCULATE_CONTAMINATION_COMMAND;
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                Ok(gatk_rs::calculate_contamination_cli::run_worker_os(env, args))
            })
        }
        "GetNormalArtifactData" => {
            let lock = reference_jvm::pinned_jvm::GET_NORMAL_ARTIFACT_DATA_COMMAND;
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                Ok(gatk_rs::get_normal_artifact_data_cli::run_worker_os(env, args))
            })
        }
        "LearnReadOrientationModel" => {
            let lock = reference_jvm::pinned_jvm::LEARN_READ_ORIENTATION_MODEL_COMMAND;
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                Ok(gatk_rs::learn_read_orientation_model_cli::run_worker_os(env, args))
            })
        }
        "ReblockGVCF" => {
            let lock = reference_jvm::pinned_jvm::REBLOCK_GVCF_COMMAND;
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                Ok(gatk_rs::reblock_gvcf::cli::run_worker_os(env, args))
            })
        }
        #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
        "AddFlowSNVQuality" => {
            let lock = reference_jvm::pinned_jvm::ADD_FLOW_SNV_QUALITY_COMMAND;
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                Ok(gatk_rs::add_flow_snv_quality_cli::run_worker_os(env, args))
            })
        }
        #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
        "FlowPairHMMAlignReadsToHaplotypes" => {
            let lock = reference_jvm::pinned_jvm::FLOW_PAIR_HMM_ALIGN_COMMAND;
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                Ok(gatk_rs::flow_pair_hmm_align_reads_to_haplotypes::cli::run_worker_os(env, args))
            })
        }
        #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
        "HaplotypeCaller" => {
            let mut lock = reference_jvm::pinned_jvm::HAPLOTYPE_CALLER_COMMAND.to_owned();
            include_genomicsdb(&mut lock, args);
            reference_jvm::with_tool_dependencies(&lock, false, |env| {
                Ok(gatk_rs::haplotype_caller_cli::run_worker_os(env, args))
            })
        }
        "GenotypeGVCFs" => {
            let lock = reference_jvm::pinned_jvm::GENOTYPE_GVCFS_COMMAND;
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                Ok(gatk_rs::genotype_gvcfs_cli::run_worker_os(env, args))
            })
        }
        "GenomicsDBImport" => {
            // Even an import with only -V and a relative output path needs the native library.
            let lock = reference_jvm::pinned_jvm::GENOMICS_DB_IMPORT_COMMAND;
            reference_jvm::with_tool_dependencies(lock, false, |env| {
                let code = gatk_rs::genomicsdb_import_cli::run_worker_status(env, args);
                if code != 0 {
                    // A failed GenomicsDB future can leave a non-daemon pool
                    // waiting forever in DestroyJavaVM. Match Main.mainEntry
                    // only here, after tool cleanup and diagnostic reporting.
                    use std::io::Write;
                    let _ = std::io::stdout().flush();
                    let _ = std::io::stderr().flush();
                    for name in ["out", "err"] {
                        let stream = env.get_static_field("java/lang/System", name, "Ljava/io/PrintStream;")
                            .and_then(|v| v.l()).map_err(|e| e.to_string())?;
                        env.call_method(stream, "flush", "()V", &[]).map_err(|e| e.to_string())?;
                    }
                    env.call_static_method("java/lang/System", "exit", "(I)V", &[i32::from(code).into()])
                        .map_err(|e| e.to_string())?;
                }
                Ok(ExitCode::from(code))
            })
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
        "GatherNormalArtifactData" | "GatherPileupSummaries" | "GatherTranches" | "MergeMutectStats" => {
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
                    "GatherNormalArtifactData" => gatk_rs::gather_normal_artifact_data::run_worker_os(env, args),
                    "GatherTranches" => gatk_rs::gather_tranches::run_worker_os(env, args),
                    "MergeMutectStats" => gatk_rs::merge_mutect_stats::run_worker_os(env, args),
                    _ => gatk_rs::gather_pileup_summaries::run_worker_os(env, args),
                })
            })
        }
        "SplitIntervals" | "CalculateAverageCombinedAnnotations" | "ValidateVariants" | "UpdateVCFSequenceDictionary" | "RemoveNearbyIndels" | "AnnotateVcfWithExpectedAlleleFraction" | "CreateSomaticPanelOfNormals" | "NuMTFilterTool" | "MTLowHeteroplasmyFilterTool" | "FilterVariantTranches" => {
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
            if matches!(mode,"NuMTFilterTool" | "CreateSomaticPanelOfNormals") { lock.push_str(include_str!("commons-math3-3.5.sha256")); }
            if mode == "AnnotateVcfWithExpectedAlleleFraction" {
                lock.push_str(include_str!("opencsv-release.sha256"));
                lock.push_str(include_str!("opencsv-reader-release.sha256"));
                lock.push_str(include_str!("commons-math3-3.5.sha256"));
            }
            include_genomicsdb(&mut lock, args);
            reference_jvm::with_tool_dependencies(&lock, false, |env| {
                Ok(match mode {"SplitIntervals"=>gatk_rs::split_intervals::run_worker_os(env,args),"CalculateAverageCombinedAnnotations"=>gatk_rs::calculate_average_combined_annotations::run_worker_os(env,args),"FilterVariantTranches"=>gatk_rs::filter_variant_tranches::run_worker_os(env,args),"MTLowHeteroplasmyFilterTool"=>gatk_rs::mt_low_heteroplasmy_filter_tool::run_worker_os(env,args),"CreateSomaticPanelOfNormals"=>gatk_rs::create_somatic_panel_of_normals::run_worker_os(env,args),"NuMTFilterTool"=>gatk_rs::numt_filter_tool::run_worker_os(env,args),"AnnotateVcfWithExpectedAlleleFraction"=>gatk_rs::annotate_vcf_with_expected_allele_fraction::run_worker_os(env,args),"ValidateVariants"=>gatk_rs::validate_variants::run_worker_os(env,args),"RemoveNearbyIndels"=>gatk_rs::remove_nearby_indels::run_worker_os(env,args),_=>gatk_rs::update_vcf_sequence_dictionary::run_worker_os(env,args)})
            })
        }
        "CountVariants" | "CountFalsePositives" | "VariantsToTable" => {
            let mut lock = [
                reference_jvm::RELEASE_LOCK,
                include_str!("header-release.sha256"),
                include_str!("feature-release.sha256"),
                include_str!("cloud-release.sha256"),
                include_str!("variant-usage.sha256"),
            ].concat();
            if mode == "CountFalsePositives" {
                lock.push_str(include_str!("opencsv-release.sha256"));
            }
            include_genomicsdb(&mut lock, args);
            reference_jvm::with_tool_dependencies(&lock, false, |env| {
                Ok(match mode {
                    "CountFalsePositives" => gatk_rs::count_false_positives::run_worker_os(env, args),
                    "VariantsToTable" => gatk_rs::variants_to_table::run_worker_os(env, args),
                    _ => gatk_rs::count_variants::run_worker_os(env, args),
                })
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

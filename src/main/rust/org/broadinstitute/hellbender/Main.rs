//! Native tool dispatch, corresponding to Main.java in GATK 4.7.0.0.
use std::{env, process::ExitCode};

use crate::{count_variants, variants_to_table};

/// Version fields from the checksum-locked GATK 4.7.0.0 release manifest.
const VERSION_LINES: [&str; 3] = [
    "The Genome Analysis Toolkit (GATK) v4.7.0.0",
    "HTSJDK Version: 5.0.0",
    "Picard Version: 3.5.0",
];

#[allow(non_snake_case)]
fn printVersionInfo() {
    for line in VERSION_LINES {
        println!("{line}");
    }
}

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub fn getToolDeprecationMessage(toolName: &str) -> Option<String> {
    crate::deprecated_tools_registry::DeprecatedToolsRegistry::getToolDeprecationInfo(toolName)
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn print_version_to_system_out(env: &mut jni::JNIEnv) -> crate::reference_types::HtsResult<()> {
    let out = env.get_static_field("java/lang/System", "out", "Ljava/io/PrintStream;")?.l()?;
    use crate::runtime_utils;
    let name = runtime_utils::getToolkitName(env)?;
    let version = runtime_utils::getVersion(env)?;
    let first = env.new_string(format!("{name} v{version}"))?;
    env.call_method(&out, "println", "(Ljava/lang/String;)V", &[(&first).into()])?;
    if let Some(attrs) = runtime_utils::getManifest(env)? {
        for (label, key) in [("HTSJDK", "htsjdk-Version"), ("Picard", "Picard-Version")] {
            let value = runtime_utils::attribute(env, &attrs, key)?;
            let line = env.new_string(format!("{label} Version: {value}"))?;
            env.call_method(&out, "println", "(Ljava/lang/String;)V", &[(&line).into()])?;
        }
    }
    Ok(())
}

#[allow(non_snake_case)]
pub fn mainEntry() -> ExitCode {
    #[cfg(not(feature = "jvm-free"))]
    if env::var_os("RUGATK_BACKEND").is_some_and(|backend| backend == "jvm-free") {
        eprintln!("RUGATK_BACKEND=jvm-free requires a JVM-free RuGATK executable");
        return ExitCode::from(69);
    }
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
    // A JVM-free executable can only dispatch tools that have a native entry.
    // Use the same ordered registry for --list and for the dispatch guard.
    #[cfg(feature = "jvm-free")]
    {
        use crate::read_walker_native::sam::SAMWriterReadWalker;
        const TOOLS: &[&str] = &[
            "CountBases", "CountReads", "GenomicsDBImport", "GenotypeGVCFs",
            "CountVariants", "Concordance", "CountBasesInReference",
            "CountFalsePositives", "FastaReferenceMaker", "FastaAlternateReferenceMaker", "GetSampleName",
            "IndexFeatureFile", "FlagStat", "PrintReadsHeader", "EvaluateInfoFieldConcordance",
            "ReferenceBlockConcordance", "AnnotateIntervals", "PreprocessIntervals",
            "VCFComparator", "VariantRecalibrator", "ApplyVQSR", "ExtractVariantAnnotations", "TrainVariantAnnotationsModel", "NVScoreVariants", "ScoreVariantAnnotations", "ValidateBasicSomaticShortMutations", "AnnotateVcfWithBamDepth", "FilterIntervals", "CalculateMixingFractions",
            "PrintBGZFBlockInformation", "CollectReadCounts", "CRAMIssue8768Detector", "CompareBaseQualities",
            "SplitCRAM",
            "DumpTabixIndex",
            "GetPileupSummaries",
            "GatherPileupSummaries",
            "CalculateContamination",
            "GetNormalArtifactData",
            "GatherNormalArtifactData",
            "MergeMutectStats",
            "ShiftFasta",
            "GatherTranches",
            "FilterVariantTranches",
            "RemoveNearbyIndels",
            "UpdateVCFSequenceDictionary",
            "AnnotateVcfWithExpectedAlleleFraction",
            "MTLowHeteroplasmyFilterTool",
            "NuMTFilterTool",
            "CreateSomaticPanelOfNormals",
            "CalculateAverageCombinedAnnotations",
            "ValidateVariants",
            "LeftAlignAndTrimVariants",
            "VariantsToTable",
            "CompareIntervalLists",
            "SplitIntervals",
            "LearnReadOrientationModel",
            "CollectF1R2Counts",
            "VariantFiltration",
            "PrintFileDiagnostics",
            "GatherVcfsCloud", "TransferReadTags", "PostProcessReadsForRSEM", "PrintDistantMates",
            "CallCopyRatioSegments", "ConvertCountsToDepthFile", "CondenseDepthEvidence",
            "PrintReadCounts", "PrintSVEvidence", "GeneExpressionEvaluation", "SiteDepthtoBAF", "CollectSVEvidence", "ModelSegments",
            "CombineSegmentBreakpoints",
            "TagGermlineEvents",
            "ConvertHeaderlessHadoopBamShardToBam",
            "CreateHadoopBamSplittingIndex",
            "DenoiseReadCounts",
            "PlotDenoisedCopyRatios", "PlotModeledSegments",
            "CreateReadCountPanelOfNormals",
            "HaplotypeBasedVariantRecaller",
            "SplitNCigarReads", "ASEReadCounter", "MethylationTypeCaller", "DepthOfCoverage", "CallableLoci", "Pileup", "CheckPileup", "ClipReads", "PrintReads", "UnmarkDuplicates", "AddOriginalAlignmentTags",
            "FixMisencodedBaseQualityReads",
            "RevertBaseQualityScores",
            "ApplyBQSR",
            "AnalyzeCovariates",
            #[cfg(feature = "gkl-bgzf")]
            "ComposeSTRTableFile",
            #[cfg(feature = "gkl-bgzf")]
            "CalibrateDragstrModel",
            #[cfg(feature = "gkl-bgzf")]
            "VariantEval",
            #[cfg(feature = "gkl-bgzf")]
            "AlleleFrequencyQC",
            #[cfg(feature = "gkl-bgzf")]
            "CalculateGenotypePosteriors",
            #[cfg(feature = "gkl-bgzf")]
            "SelectVariants",
            #[cfg(feature = "gkl-bgzf")]
            "VariantAnnotator",
            #[cfg(feature = "gkl-bgzf")]
            "SVAnnotate",
            #[cfg(feature = "gkl-bgzf")]
            "SVConcordance",
            #[cfg(feature = "gkl-bgzf")]
            "GroupedSVCluster",
            #[cfg(feature = "gkl-bgzf")]
            "SVCluster",
            #[cfg(feature = "gkl-bgzf")]
            "JointGermlineCNVSegmentation",
            #[cfg(feature = "gkl-bgzf")]
            "FilterFuncotations",
            #[cfg(feature = "gkl-bgzf")]
            "FuncotateSegments",
            #[cfg(feature = "gkl-bgzf")]
            "Funcotator",
            #[cfg(feature = "gkl-bgzf")]
            "SVStratify",
            #[cfg(feature = "gkl-bgzf")]
            "CombineGVCFs",
            #[cfg(feature = "gkl-bgzf")]
            "GnarlyGenotyper",
            "BaseRecalibrator",
            "GatherBQSRReports",
            "SplitReads",
            "LeftAlignIndels",
            #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
            "BwaMemIndexImageCreator",
            "GtfToBed", "CompareReferences", "CheckReferenceCompatibility",
            "GroundTruthScorer",
            "FlowFeatureMapper",
            "AddFlowBaseQuality",
            "AddFlowSNVQuality",
            "ReadAnonymizer",
            "CollectAllelicCounts",
            "CollectAllelicCountsSpark", "PrintVariantsSpark", "PrintReadsSpark", "SortSamSpark", "RevertSamSpark",
            "MarkDuplicatesSpark", "CompareDuplicatesSpark", "PileupSpark",
            "ExtractOriginalAlignmentRecordsByNameSpark",
            "CalcMetadataSpark", "ExtractSVEvidenceSpark",
            "ApplyBQSRSpark",
            "BaseRecalibratorSpark",
            "BQSRPipelineSpark",
            "CountReadsSpark", "CountBasesSpark", "CountVariantsSpark", "FlagStatSpark",
            "CollectQualityYieldMetricsSpark", "CollectInsertSizeMetricsSpark", "CollectMultipleMetricsSpark",
            "MeanQualityByCycleSpark", "QualityScoreDistributionSpark", "CollectBaseDistributionByCycleSpark",
            "MergeAnnotatedRegions", "MergeAnnotatedRegionsByAnnotation",
        ];
        if args.is_empty() && matches!(tool, "--list" | "--help" | "-h") {
            println!("{}", TOOLS.join("\n"));
            return ExitCode::SUCCESS;
        }
        if args.is_empty() && matches!(tool, "--version" | "-version") {
            printVersionInfo();
            return ExitCode::SUCCESS;
        }
        if !TOOLS.contains(&tool) {
            if let Some(message) = getToolDeprecationMessage(tool) {
                // Main.extractCommandLineProgram checks for version flags before
                // reporting a retired command, even when other arguments are present.
                if args.iter().any(|a| a == "--version" || a == "-version") {
                    printVersionInfo();
                    return ExitCode::SUCCESS;
                }
                // Show only commands that can run in this build, as --help does.
                eprintln!("{}", TOOLS.join("\n"));
                return crate::variant_walker::native::report(Err(
                    crate::variant_walker::native::user(message),
                ));
            }
            eprintln!("{tool} is not available in the JVM-free build");
            return ExitCode::from(69);
        }
        if matches!(args, [arg] if arg == "--version" || arg == "-version") {
            printVersionInfo();
            return ExitCode::SUCCESS;
        }
        match tool {
            "CountReads" | "CountBases" | "FlagStat" => return crate::read_walker_native::run_os(tool, args),
            "GetSampleName" => return crate::get_sample_name_native::run_os(args),
            "PrintReadsHeader" => return crate::print_reads_header_native::run_os(args),
            "AnnotateIntervals" => return crate::annotate_intervals::run_os(args),
            "PreprocessIntervals" => return crate::preprocess_intervals::run_os(args),
            "ApplyVQSR" => return crate::apply_vqsr::run_os(args),
            "VCFComparator" => return crate::vcf_comparator::run_os(args),
            "VariantRecalibrator" => return crate::variant_recalibrator::run_os(args),
            "ExtractVariantAnnotations" => return crate::extract_variant_annotations::run_os(args),
            "NVScoreVariants" => return crate::nv_score_variants::run_os(args),
            "ScoreVariantAnnotations" => return crate::score_variant_annotations::run_os(args),
            "TrainVariantAnnotationsModel" => return crate::train_variant_annotations_model::run_os(args),
            "ValidateBasicSomaticShortMutations" => return crate::validate_basic_somatic_short_mutations::run_os(args),
            "AnnotateVcfWithBamDepth" => return crate::annotate_vcf_with_bam_depth::run_cli_os(args),
            "FilterIntervals" => return crate::filter_intervals::run_os(args),
            "CalculateMixingFractions" => return crate::calculate_mixing_fractions::run_cli_os(args),
            "PrintBGZFBlockInformation" => return crate::print_bgzf_block_information::run_native_os(args),
            "CollectReadCounts" => return crate::collect_read_counts::run_os(args),
            "ConvertHeaderlessHadoopBamShardToBam" => return crate::convert_headerless_hadoop_bam_shard_to_bam::run_cli_os(args),
            "CreateHadoopBamSplittingIndex" => return crate::create_hadoop_bam_splitting_index::run_cli_os(args),
            "DenoiseReadCounts" => return crate::denoise_read_counts::run_os(args),
            "PlotDenoisedCopyRatios" => return crate::plot_denoised_copy_ratios::run_os(args),
            "PlotModeledSegments" => return crate::plot_modeled_segments::run_os(args),
            "CreateReadCountPanelOfNormals" => return crate::create_read_count_panel_of_normals::run_os(args),
            "SplitNCigarReads" => return crate::split_n_cigar_reads::run_os(args),
            "ASEReadCounter" => return crate::ase_read_counter::run_os(args),
            "MethylationTypeCaller" => return crate::methylation_type_caller::run_os(args),
            "DepthOfCoverage" => return crate::depth_of_coverage::run_os(args),
            "CallableLoci" => return crate::callable_loci::run_os(args),
            "CheckPileup" => return crate::check_pileup::run_os(args),
            "Pileup" => return crate::pileup::run_os(args),
            "HaplotypeBasedVariantRecaller" => return crate::haplotype_based_variant_recaller::HaplotypeBasedVariantRecaller::run_os(args),
            "ClipReads" => return crate::clip_reads::run_os(args),
            "PrintReads" => return crate::print_reads_native::PrintReads::run_os(args),
            "UnmarkDuplicates" => return crate::unmark_duplicates_native::UnmarkDuplicates::run_os(args),
            "AddOriginalAlignmentTags" => return crate::add_original_alignment_tags_native::AddOriginalAlignmentTags::run_os(args),
            "FixMisencodedBaseQualityReads" => return crate::fix_misencoded_base_quality_reads_native::FixMisencodedBaseQualityReads::run_os(args),
            "RevertBaseQualityScores" => return crate::revert_base_quality_scores_native::RevertBaseQualityScores::run_os(args),
            "ApplyBQSR" => return crate::apply_bqsr::ApplyBQSR::run_os(args),
            "AnalyzeCovariates" => return crate::analyze_covariates::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "ComposeSTRTableFile" => return crate::compose_str_table_file::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "CalibrateDragstrModel" => return crate::calibrate_dragstr_model::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "VariantEval" => return crate::variant_eval::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "AlleleFrequencyQC" => return crate::variant_eval::allele_frequency_qc::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "CalculateGenotypePosteriors" => return crate::calculate_genotype_posteriors::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SelectVariants" => return crate::select_variants_native::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "VariantAnnotator" => return crate::variant_annotator::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SVAnnotate" => return crate::sv_annotate::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SVConcordance" => return crate::sv_concordance::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "GroupedSVCluster" => return crate::grouped_sv_cluster::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SVCluster" => return crate::sv_cluster::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "JointGermlineCNVSegmentation" => return crate::joint_germline_cnv_segmentation::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "FilterFuncotations" => return crate::filter_funcotations::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "FuncotateSegments" => return crate::funcotate_segments::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "Funcotator" => return crate::funcotate_segments::variant::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SVStratify" => return crate::sv_stratify::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "CombineGVCFs" => return crate::combine_gvcfs::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "GnarlyGenotyper" => return crate::gnarly_genotyper::run_os(args),
            "BaseRecalibrator" => return crate::base_recalibrator::native::run_os(args),
            "GatherBQSRReports" => return crate::gather_bqsr_reports::run_os(args),
            "SplitReads" => return crate::split_reads_native::run_os(args),
            "CheckReferenceCompatibility" => return crate::check_reference_compatibility::run_os(args),
            #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
            "BwaMemIndexImageCreator" => return crate::bwa_mem_index_image_creator::run_os(args),
            "CompareReferences" => return crate::compare_references::run_os(args),
            "LeftAlignIndels" => return crate::left_align_indels::LeftAlignIndels::run_os(args),
            "GtfToBed" => return crate::gtf_to_bed::run_os(args),
            "AddFlowSNVQuality" => return crate::add_flow_snv_quality_native::AddFlowSNVQuality::run_os(args),
            "GroundTruthScorer" => return crate::ground_truth_scorer::GroundTruthScorer::run_os(args),
            "FlowFeatureMapper" => return crate::flow_feature_mapper::FlowFeatureMapper::run_os(args),
            "AddFlowBaseQuality" => return crate::add_flow_base_quality::AddFlowBaseQuality::run_os(args),
            "ReadAnonymizer" => return crate::read_anonymizer::ReadAnonymizer::run_os(args),
            "CollectAllelicCounts" => return crate::collect_allelic_counts::run_os(args),
            "CollectAllelicCountsSpark" => return crate::collect_allelic_counts_spark::run_os(args),
            "CountReadsSpark" | "CountBasesSpark" | "CountVariantsSpark" | "FlagStatSpark" | "PrintVariantsSpark"
            | "PrintReadsSpark" | "SortSamSpark" | "RevertSamSpark"
            | "MarkDuplicatesSpark" | "CompareDuplicatesSpark" | "PileupSpark"
            | "ExtractOriginalAlignmentRecordsByNameSpark"

            | "CalcMetadataSpark" | "ExtractSVEvidenceSpark"
            | "ApplyBQSRSpark"
            | "BaseRecalibratorSpark"
            | "BQSRPipelineSpark"
            | "CollectQualityYieldMetricsSpark" | "CollectInsertSizeMetricsSpark" | "CollectMultipleMetricsSpark"
            | "MeanQualityByCycleSpark"
            | "QualityScoreDistributionSpark" | "CollectBaseDistributionByCycleSpark" =>
                return crate::gatk_spark_tool::run_os(tool,args),
            "ConvertCountsToDepthFile" => return crate::convert_counts_to_depth_file::run_os(args),
            "PrintReadCounts" => return crate::print_read_counts::run_os(args),
            "CollectSVEvidence" => return crate::collect_sv_evidence::run_os(args),
            "SiteDepthtoBAF" => return crate::site_depth_to_baf::run_os(args),
            "GeneExpressionEvaluation" => return crate::gene_expression_evaluation::run_os(args),
            "PrintSVEvidence" => return crate::print_sv_evidence::run_os(args),
            "CondenseDepthEvidence" => return crate::condense_depth_evidence::run_os(args),
            "CallCopyRatioSegments" => return crate::call_copy_ratio_segments::run_os(args),
            "ModelSegments" => return crate::model_segments::run_os(args),
            "CombineSegmentBreakpoints" => return crate::combine_segment_breakpoints::run_os(args),
            "TagGermlineEvents" => return crate::tag_germline_events::run_os(args),
            "MergeAnnotatedRegions" => return crate::merge_annotated_regions::run_os(args),
            "MergeAnnotatedRegionsByAnnotation" => return crate::merge_annotated_regions_by_annotation::run_os(args),
            "CRAMIssue8768Detector" => return crate::cram_issue8768_detector::run_cli_os(args),
            "SplitCRAM" => return crate::split_cram_native::run_os(args),
            "DumpTabixIndex" => return crate::dump_tabix_index_native::run_os(args),
            "GetPileupSummaries" => return crate::get_pileup_summaries_native::run_os(args),
            "GatherPileupSummaries" => return crate::gather_pileup_summaries_native::run_os(args),
            "CalculateContamination" => return crate::calculate_contamination_native::run_os(args),
            "GetNormalArtifactData" => return crate::get_normal_artifact_data_native::run_os(args),
            "GatherNormalArtifactData" => return crate::gather_normal_artifact_data_native::run_os(args),
            "MergeMutectStats" => return crate::merge_mutect_stats_native::run_os(args),
            "ShiftFasta" => return crate::shift_fasta_native::run_os(args),
            "GatherTranches" => return crate::gather_tranches_native::run_os(args),
            "FilterVariantTranches" => return crate::filter_variant_tranches_native::run_os(args),
            "RemoveNearbyIndels" => return crate::remove_nearby_indels_native::run_os(args),
            "UpdateVCFSequenceDictionary" => return crate::update_vcf_sequence_dictionary_native::run_os(args),
            "AnnotateVcfWithExpectedAlleleFraction" => return crate::annotate_expected_allele_fraction_native::run_os(args),
            "MTLowHeteroplasmyFilterTool" => return crate::mt_low_heteroplasmy_filter_native::run_os(args),
            "NuMTFilterTool" => return crate::numt_filter_tool_native::run_os(args),
            "CreateSomaticPanelOfNormals" => return crate::create_somatic_panel_of_normals_native::run_os(args),
            "CalculateAverageCombinedAnnotations" => return crate::calculate_average_combined_annotations_native::run_os(args),
            "ValidateVariants" => return crate::validate_variants_native::run_os(args),
            "LeftAlignAndTrimVariants" => return crate::left_align_and_trim_variants_native::run_os(args),
            "VariantsToTable" => return crate::variants_to_table_native::run_os(args),
            "CompareIntervalLists" => return crate::compare_interval_lists_native::run_os(args),
            "SplitIntervals" => return crate::split_intervals_native::run_os(args),
            "LearnReadOrientationModel" => return crate::learn_read_orientation_model_native::run_os(args),
            "CollectF1R2Counts" => return crate::collect_f1r2_counts::run_os(args),
            "VariantFiltration" => return crate::variant_filtration::run_os(args),
            "PrintFileDiagnostics" => return crate::print_file_diagnostics_native::run_os(args),
            "CompareBaseQualities" => return crate::compare_base_qualities::run_cli_os(args),
            "PrintDistantMates" => return crate::print_distant_mates::run_cli_os(args),
            "GatherVcfsCloud" => return crate::gather_vcfs_cloud::run_cli_os(args),
            "TransferReadTags" => return crate::transfer_read_tags::run_cli_os(args),
            "PostProcessReadsForRSEM" => return crate::post_process_reads_for_rsem::run_cli_os(args),
            "FastaReferenceMaker" => return crate::fasta_reference_maker::run_os(args),
            "FastaAlternateReferenceMaker" => return crate::fasta_alternate_reference_maker::run_os(args),
            _ => {}
        }
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "PrintBGZFBlockInformation" {
        return crate::print_bgzf_block_information::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "CalculateContamination" {
        return crate::calculate_contamination_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GetNormalArtifactData" {
        return crate::get_normal_artifact_data_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GetPileupSummaries" {
        return crate::get_pileup_summaries_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "ReblockGVCF" {
        return crate::reblock_gvcf::cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "LearnReadOrientationModel" {
        return crate::learn_read_orientation_model_cli::run_os(args);
    }
    #[cfg(all(feature = "htsjdk-jni",feature = "jdk-math"))]
    if tool == "AddFlowSNVQuality" {
        return crate::add_flow_snv_quality_cli::run_os(args);
    }
    #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
    if tool == "FlowPairHMMAlignReadsToHaplotypes" {
        return crate::flow_pair_hmm_align_reads_to_haplotypes::cli::run_os(args);
    }
    #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
    if tool=="HaplotypeCaller" {
        return crate::haplotype_caller_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GenotypeGVCFs" {
        return crate::genotype_gvcfs_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GenomicsDBImport" {
        return crate::genomicsdb_import_cli::run_os(args);
    }
    #[cfg(all(feature = "native-import-cli", not(feature = "htsjdk-jni")))]
    if tool == "GenomicsDBImport" || (cfg!(feature = "jvm-free") && tool == "GenotypeGVCFs") {
        let user_error = |message: &str| {
            eprintln!("***********************************************************************\n\nA USER ERROR has occurred: {message}\n\n***********************************************************************\nSet the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
        };
        let parsed = match crate::joint_arguments::parse_os(tool, args) {
            Ok(parsed) => parsed,
            Err(error) => {
                if matches!(error, crate::joint_arguments::ArgumentError::User(_)) {
                    user_error(&error.to_string());
                } else {
                    eprintln!("{error}");
                }
                return ExitCode::from(error.exit_code());
            }
        };
        if matches!(parsed.action, crate::joint_arguments::Action::Version) {
            printVersionInfo();
            return ExitCode::SUCCESS;
        }
        let result = match tool {
            #[cfg(feature = "jvm-free")]
            "GenotypeGVCFs" => crate::genotype_gvcfs_native::run(&parsed),
            _ => crate::genomicsdb_import_native_cli::run(&parsed),
        };
        return match result {
            Ok(()) => ExitCode::SUCCESS,
            Err(error) => {
                // A GenomicsDB bootstrap I/O failure has exit code 1 like
                // a command-line error, but has no UserException banner.
                if matches!(error.0, 1 | 2) && !error.1.starts_with("java.io.IOException: ") {
                    user_error(&error.1);
                }else{
                    eprintln!("{error}");
                }
                ExitCode::from(error.0)
            }
        };
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "PrintFileDiagnostics" {
        return crate::print_file_diagnostics::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "DumpTabixIndex" { return crate::dump_tabix_index::run_os(args); }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "SplitCRAM" { return crate::split_cram::run_os(args); }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "CheckReferenceCompatibility" {
        return crate::check_reference_compatibility::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GatherNormalArtifactData" {
        return crate::gather_normal_artifact_data::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "MergeMutectStats" { return crate::merge_mutect_stats::run_os(args); }
    #[cfg(feature="htsjdk-jni")]
    if tool == "GatherTranches" { return crate::gather_tranches::run_os(args); }
    #[cfg(feature="htsjdk-jni")]
    if tool == "GatherPileupSummaries" {
        return crate::gather_pileup_summaries::run_os(args);
    }
    #[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
    if tool == "CountBasesInReference" {
        return crate::count_bases_in_reference::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "ShiftFasta" {
        return crate::shift_fasta::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if matches!(
        tool,
        "AddOriginalAlignmentTags" | "PrintReadsHeader" | "PrintReads" | "SplitReads" | "UnmarkDuplicates"
            | "FixMisencodedBaseQualityReads" | "RevertBaseQualityScores"
            | "GetSampleName"
            | "CountReads"
            | "CountBases"
            | "FlagStat"
    ) {
        let class = "org.broadinstitute.hellbender.Main";
        let _calls = crate::java_stack_trace::CallerScope::enter(&[
            crate::java_stack_trace::Site::new(class, "main", "Main.java", 306),
            crate::java_stack_trace::Site::new(class, "mainEntry", "Main.java", 209),
            crate::java_stack_trace::Site::new(class, "runCommandLineProgram", "Main.java", 166),
        ]);
        return match tool {
            "CountReads" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::CountReads,
                args,
            ),
            "CountBases" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::CountBases,
                args,
            ),
            "FlagStat" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::FlagStat,
                args,
            ),
            "GetSampleName" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::SampleName,
                args,
            ),
            "PrintReads" => crate::print_reads::run_os(args),
            "AddOriginalAlignmentTags" => crate::add_original_alignment_tags::run_os(args),
            "UnmarkDuplicates" => crate::unmark_duplicates::run_os(args),
            "RevertBaseQualityScores" => crate::revert_base_quality_scores::run_os(args),
            "FixMisencodedBaseQualityReads" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::FixMisencodedBaseQualityReads, args,
            ),
            "SplitReads" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::SplitReads, args,
            ),
            _ => crate::print_reads_header::run_os(args),
        };
    }
    match tool {
        "FilterVariantTranches" => return crate::filter_variant_tranches::run_cli_os(args),
        "MTLowHeteroplasmyFilterTool" => return crate::mt_low_heteroplasmy_filter_tool::run_cli_os(args),
        "CreateSomaticPanelOfNormals" => return crate::create_somatic_panel_of_normals::run_cli_os(args),
        "NuMTFilterTool" => return crate::numt_filter_tool::run_cli_os(args),
        "AnnotateVcfWithExpectedAlleleFraction" => return crate::annotate_vcf_with_expected_allele_fraction::run_cli_os(args),
        "RemoveNearbyIndels" => return crate::remove_nearby_indels::run_cli_os(args),
        "UpdateVCFSequenceDictionary" => return crate::update_vcf_sequence_dictionary::run_cli_os(args),
        _ => {}
    }
    if !matches!(tool, "-h" | "--help")
        && argv
            .iter()
            .any(|arg| arg == "-version" || arg == "--version")
    {
        #[cfg(feature = "htsjdk-jni")]
        if let Some(class) = picard::registered_class(tool) {
            return picard::run(class, args);
        }
        printVersionInfo();
        return ExitCode::SUCCESS;
    }
    match tool {
        "IndexFeatureFile" => return crate::index_feature_file::run_cli_os(args),
        "ValidateVariants" => return crate::validate_variants::run_cli_os(args),
        "SplitIntervals" => return crate::split_intervals::run_cli_os(args),
        "CalculateAverageCombinedAnnotations" => return crate::calculate_average_combined_annotations::run_cli_os(args),
        "CountFalsePositives" => return crate::count_false_positives::run_cli_os(args),
        #[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
        "Concordance" => return crate::concordance::run_cli_os(args),
        #[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
        "ReferenceBlockConcordance" => return crate::reference_block_concordance::run_cli_os(args),
        #[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
        "EvaluateInfoFieldConcordance" => return crate::evaluate_info_field_concordance::run_cli_os(args),
        "CountVariants" => return count_variants::run_cli_os(args),
        _ => {}
    }
    #[cfg(feature = "htsjdk-jni")]
    if let Some(class) = picard::registered_class(tool) {
        return picard::run(class, args);
    }
    let args: Vec<_> = env::args().skip(2).collect();
    let args = &args[..];
    let result = match tool {
        "CompareIntervalLists" => return crate::compare_interval_lists::run_cli(args),
        "FastaReferenceMaker" => return crate::fasta_reference_maker::run_cli(args),
        "FastaAlternateReferenceMaker" => {
            return crate::fasta_alternate_reference_maker::run_cli(args)
        }
        "CountBasesInReference" => return crate::count_bases_in_reference::run_cli(args),
        "CountReads" | "CountBases" | "FlagStat" | "GetSampleName" => {
            return crate::run_read_cli(tool, args)
        }
        "VariantsToTable" => return variants_to_table::run_cli(args),
        "--list" | "--help" | "-h" if args.is_empty() => {
            const TOOLS: &[&str] = &[
                #[cfg(feature = "htsjdk-jni")]
                "AddOriginalAlignmentTags",
                "AnnotateVcfWithExpectedAlleleFraction",
                "CalculateAverageCombinedAnnotations",
                #[cfg(feature = "htsjdk-jni")]
                "CalculateContamination",
                #[cfg(feature = "htsjdk-jni")]
                "CheckReferenceCompatibility",
                "CompareIntervalLists",
                "CountBases",
                "CountBasesInReference",
                "CountFalsePositives",
                "CountReads",
                "CountVariants",
                "CreateSomaticPanelOfNormals",
                #[cfg(feature = "htsjdk-jni")]
                "DumpTabixIndex",
                "FastaAlternateReferenceMaker",
                "FastaReferenceMaker",
                "FilterVariantTranches",
                "FlagStat",
                #[cfg(feature = "htsjdk-jni")]
                "GatherNormalArtifactData",
                #[cfg(feature = "htsjdk-jni")]
                "GatherPileupSummaries",
                #[cfg(feature = "htsjdk-jni")]
                "GatherTranches",
                #[cfg(any(feature = "htsjdk-jni", feature = "native-import-cli"))]
                "GenomicsDBImport",
                #[cfg(feature = "htsjdk-jni")]
                "GenotypeGVCFs",
                #[cfg(all(feature = "htsjdk-jni",feature = "jdk-math"))]
                "AddFlowSNVQuality",
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                "FlowPairHMMAlignReadsToHaplotypes",
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                "HaplotypeCaller",
                #[cfg(feature = "htsjdk-jni")]
                "LearnReadOrientationModel",
                #[cfg(feature = "htsjdk-jni")]
                "ReblockGVCF",
                #[cfg(feature = "htsjdk-jni")]
                "GetNormalArtifactData",
                #[cfg(feature = "htsjdk-jni")]
                "GetPileupSummaries",
                "GetSampleName",
                "IndexFeatureFile",
                "MTLowHeteroplasmyFilterTool",
                #[cfg(feature = "htsjdk-jni")]
                "MergeMutectStats",
                "NuMTFilterTool",
                #[cfg(feature = "htsjdk-jni")]
                "PrintBGZFBlockInformation",
                #[cfg(feature = "htsjdk-jni")]
                "FixMisencodedBaseQualityReads",
                #[cfg(feature = "htsjdk-jni")]
                "PrintFileDiagnostics",
                #[cfg(feature = "htsjdk-jni")]
                "PrintReads",
                #[cfg(feature = "htsjdk-jni")]
                "PrintReadsHeader",
                #[cfg(feature = "htsjdk-jni")]
                "RevertBaseQualityScores",
                #[cfg(feature = "htsjdk-jni")]
                "ShiftFasta",
                #[cfg(feature = "htsjdk-jni")]
                "SplitCRAM",
                #[cfg(feature = "htsjdk-jni")]
                "SplitIntervals",
                #[cfg(feature = "htsjdk-jni")]
                "SplitReads",
                #[cfg(feature = "htsjdk-jni")]
                "UnmarkDuplicates",
                "RemoveNearbyIndels",
                "UpdateVCFSequenceDictionary",
                "ValidateVariants",
                "VariantsToTable",
            ];
            println!("{}", TOOLS.join("\n"));
            #[cfg(feature = "htsjdk-jni")]
            for name in picard::registered_names() {
                println!("{name}");
            }
            Ok(())
        }
        _ if tool.starts_with('-') => {
            let message = format!("'{tool}' is not a valid command.\n");
            eprintln!("***********************************************************************\n\nA USER ERROR has occurred: {message}\n\n***********************************************************************\nSet the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
            return ExitCode::from(2);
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

// Main.extractCommandLineProgram asks the caller's context ClassLoader for the program packages.
// The original empty package directory is retained in the locked JAR so a host's delegation
// policy can expose or hide the native GATK namespace as it does the original Java namespace.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn discoverProgramPackage(
    env: &mut jni::JNIEnv,
) -> crate::reference_types::HtsResult<bool> {
    let finder = env.new_object(
        "org/broadinstitute/barclay/argparser/ClassFinder",
        "()V",
        &[],
    )?;
    let system = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let name = env.new_string("picard.cmdline.CommandLineProgram")?;
    let base = env
        .call_static_method(
            "java/lang/Class",
            "forName",
            "(Ljava/lang/String;ZLjava/lang/ClassLoader;)Ljava/lang/Class;",
            &[(&name).into(), false.into(), (&system).into()],
        )?
        .l()?;
    for package in ["org.broadinstitute.hellbender", "picard"] {
        let package = env.new_string(package)?;
        env.call_method(
            &finder,
            "find",
            "(Ljava/lang/String;Ljava/lang/Class;)V",
            &[(&package).into(), (&base).into()],
        )?;
    }

    let thread = env
        .call_static_method(
            "java/lang/Thread",
            "currentThread",
            "()Ljava/lang/Thread;",
            &[],
        )?
        .l()?;
    let loader = env
        .call_method(
            thread,
            "getContextClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let package = env.new_string("org/broadinstitute/hellbender")?;
    let urls = env
        .call_method(
            loader,
            "getResources",
            "(Ljava/lang/String;)Ljava/util/Enumeration;",
            &[(&package).into()],
        )?
        .l()?;
    Ok(env.call_method(urls, "hasMoreElements", "()Z", &[])?.z()?)
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn unknownCommandInEmptyPackage(
    env: &mut jni::JNIEnv,
    name: &str,
) -> crate::reference_types::HtsResult<()> {
    // Main.printUsage with no discovered program groups, followed by getSuggestedAlternateCommand.
    const BOLDRED: &str = "\x1b[1m\x1b[31m";
    const GREEN: &str = "\x1b[32m";
    const WHITE: &str = "\x1b[37m";
    const KNRM: &str = "\x1b[0m";
    let usage=format!("{BOLDRED}USAGE:  {GREEN}<program name>{BOLDRED} [-h]\n\n{KNRM}{BOLDRED}Available Programs:\n{KNRM}{WHITE}{}\n{KNRM}", "-".repeat(86));
    crate::command_line_program::printErrorLine(env, &usage)?;
    Err(crate::reference_types::Failure(
        2,
        format!("'{name}' is not a valid command.\n"),
    ))
}

/// Finish the top-level native executable after all command calls have returned.
/// Embedding callers retain the runtime across invocations.
///
/// # Safety
/// The calling executable must own process termination, with no live or future
/// attachments or callbacks to the shared read JVM.
#[doc(hidden)]
pub unsafe fn finish_cli(status: ExitCode) -> ExitCode {
    #[cfg(feature = "htsjdk-jni")]
    if let Err(error) = unsafe { crate::read_runtime::shutdown_cli_vm() } {
        eprintln!("{}", error.1);
        if status == ExitCode::SUCCESS {
            return ExitCode::from(error.0);
        }
    }
    status
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn printStackTraceOnUserExceptions(
    env: &mut jni::JNIEnv,
) -> crate::reference_types::HtsResult<bool> {
    let key = env.new_string("GATK_STACKTRACE_ON_USER_EXCEPTION")?;
    let value = env
        .call_static_method(
            "java/lang/System",
            "getenv",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into()],
        )?
        .l()?;
    let true_string = env.new_string("true")?;
    if env
        .call_method(
            true_string,
            "equals",
            "(Ljava/lang/Object;)Z",
            &[(&value).into()],
        )?
        .z()?
    {
        return Ok(true);
    }
    Ok(env
        .call_static_method(
            "java/lang/Boolean",
            "getBoolean",
            "(Ljava/lang/String;)Z",
            &[(&key).into()],
        )?
        .z()?)
}

#[cfg(feature = "htsjdk-jni")]
mod picard {
    use crate::command_line_program::{platformArguments, printDecoratedUserException, printErrorLine};
    use crate::java_stack_trace::Site;
    use crate::picard_command_line_program_executor::PicardCommandLineProgramExecutor;
    use crate::reference_types::{Failure, HtsResult};
    use jni::objects::{JClass, JObject, JObjectArray};
    use jni::JNIEnv;
    use std::{ffi::OsString, process::ExitCode};

    const CLASSES: &str = include_str!("../../../bridge/picard-tools.list");
    const LOCK: &str = include_str!("../../../bridge/picard-release.sha256");

    pub(super) fn registered_names() -> impl Iterator<Item = &'static str> {
        CLASSES.lines().filter_map(|class| class.rsplit('/').next())
    }

    pub(super) fn registered_class(name: &str) -> Option<&'static str> {
        CLASSES.lines().find(|class| class.rsplit('/').next() == Some(name))
    }

    fn extract_command_line_program<'a>(env: &mut JNIEnv<'a>, class: &str)
        -> HtsResult<PicardCommandLineProgramExecutor<'a>> {
        // Barclay uses the context loader during its package scan. In particular this
        // preserves the lookup behavior when the launcher supplies a custom loader.
        let finder = env.new_object("org/broadinstitute/barclay/argparser/ClassFinder", "()V", &[])?;
        let base = env.find_class("picard/cmdline/CommandLineProgram")?;
        for package in ["org.broadinstitute.hellbender", "picard"] {
            let package = env.new_string(package)?;
            env.call_method(&finder, "find", "(Ljava/lang/String;Ljava/lang/Class;)V",
                &[(&package).into(), (&base).into()])?;
        }
        let classes = env.call_method(&finder, "getClasses", "()Ljava/util/Set;", &[])?.l()?;
        let iter = env.call_method(classes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let wanted = class.replace('/', ".");
        while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
            let found = env.with_local_frame_returning_local(12, |env| {
                let found = env.call_method(&iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let name = jni::objects::JString::from(
                    env.call_method(&found, "getName", "()Ljava/lang/String;", &[])?.l()?);
                let name: String = env.get_string(&name)?.into();
                Ok::<_, jni::errors::Error>(if name == wanted { found } else { JObject::null() })
            })?;
            if !found.is_null() {
                let c = JClass::from(found);
                return Ok(PicardCommandLineProgramExecutor::new(env.new_object(c, "()V", &[])?));
            }
        }
        Err(Failure(2, format!("'{}' is not a valid command.\n", class.rsplit('/').next().unwrap_or(class))))
    }

    fn arguments<'a>(env: &mut JNIEnv<'a>, args: &[String]) -> HtsResult<JObjectArray<'a>> {
        let values = env.new_object_array(i32::try_from(args.len()).map_err(|e| e.to_string())?,
            "java/lang/String", JObject::null())?;
        for (i, arg) in args.iter().enumerate() {
            let value = env.auto_local(env.new_string(arg)?);
            env.set_object_array_element(&values, i as i32, &value)?;
        }
        Ok(values)
    }

    fn instance_main(env: &mut JNIEnv, class: &str, args: &[OsString]) -> HtsResult<u8> {
        crate::utils::forceJVMLocaleToUSEnglish(env)?;
        let key = env.new_string("picard.useLegacyParser")?;
        let value = env.new_string("false")?;
        env.call_static_method("java/lang/System", "setProperty",
            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;", &[(&key).into(), (&value).into()])?;
        crate::logging_utils::initialize(env)?;
        let args = platformArguments(env, args)?;
        let _config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &args)?;
        if args.iter().any(|value| matches!(value.as_str(), "-version" | "--version")) {
            super::print_version_to_system_out(env)?;
            return Ok(0);
        }
        let program = extract_command_line_program(env, class)?;
        let args = arguments(env, &args)?;
        let result = program.instanceMain(env, &args).map_err(|error| {
            let main = "org.broadinstitute.hellbender.Main";
            let mut failure = Failure::from(error);
            for site in [
                Site::new("org.broadinstitute.hellbender.cmdline.PicardCommandLineProgramExecutor",
                    "instanceMain", "PicardCommandLineProgramExecutor.java", 37),
                Site::new(main, "runCommandLineProgram", "Main.java", 166),
                Site::new(main, "mainEntry", "Main.java", 209),
                Site::new(main, "main", "Main.java", 306),
            ] {
                failure = site.propagates(env, failure);
            }
            failure
        })?;
        let (value, status) = match result {
            Ok(value) => (value, 0),
            Err(error) => (error.getToolReturnCode(), 4),
        };
        let output = env.get_static_field("java/lang/System", "out", "Ljava/io/PrintStream;")?.l()?;
        let message = env.new_string(format!("Tool returned:\n{value}"))?;
        env.call_method(output, "println", "(Ljava/lang/String;)V", &[(&message).into()])?;
        Ok(status)
    }

    // Match Main.handleStorageException, including Java's rendering of nullable fields.
    fn handle_storage_exception(env: &mut JNIEnv, exception: &JObject) -> HtsResult<()> {
        let err = env.get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?.l()?;
        let code = env.call_method(exception, "getCode", "()I", &[])?.i()?;
        printErrorLine(env, &format!("code:      {code}"))?;
        for (label, method) in [
            ("message:   ", "getMessage"),
            ("reason:    ", "getReason"),
            ("location:  ", "getLocation"),
        ] {
            let value = env.call_method(exception, method, "()Ljava/lang/String;", &[])?.l()?;
            let prefix = env.new_string(label)?;
            env.call_method(&err, "print", "(Ljava/lang/String;)V", &[(&prefix).into()])?;
            env.call_method(&err, "println", "(Ljava/lang/String;)V", &[(&value).into()])?;
        }
        let retryable = env.call_method(exception, "isRetryable", "()Z", &[])?.z()?;
        printErrorLine(env, &format!("retryable: {retryable}"))?;
        env.call_method(exception, "printStackTrace", "()V", &[])?;
        Ok(())
    }

    fn report_exception(env: &mut JNIEnv, failure: Failure) -> HtsResult<u8> {
        if env.exception_check()? {
            let exception = env.exception_occurred()?;
            env.exception_clear()?;
            if env.is_instance_of(&exception, "com/google/cloud/storage/StorageException")? {
                handle_storage_exception(env, &exception)?;
                return Ok(3);
            }
            let code = if env.is_instance_of(&exception, "java/lang/OutOfMemoryError")? {
                137
            } else if env.is_instance_of(&exception, "java/lang/Error")? {
                1
            } else {
                3
            };
            env.call_method(exception, "printStackTrace", "()V", &[])?;
            return Ok(code);
        }
        let message = if matches!(failure.0, 1 | 2) {
            printDecoratedUserException(&failure.1)
        } else { failure.1 };
        printErrorLine(env, &message)?;
        Ok(failure.0)
    }

    pub(super) fn run(class: &str, args: &[OsString]) -> ExitCode {
        let result = crate::reference_jvm::with_tool_dependencies(LOCK, false, |env| {
            instance_main(env, class, args).or_else(|error| report_exception(env, error))
                .map_err(|error| crate::reference_types::pending(env, error).1)
        });
        match result {
            Ok(code) => ExitCode::from(code),
            Err(message) => {
                eprintln!("{message}");
                ExitCode::from(3)
            }
        }
    }
}

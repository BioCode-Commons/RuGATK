//! Constants and spanning-deletion detection declared by GATKVCFConstants in GATK 4.7.0.0.
pub const CONTIG_ID_KEY: &str = "ID";
pub const CONTIG_LENGTH_KEY: &str = "length";
pub const ASSEMBLY_NAME_KEY: &str = "assembly";
pub const ALLELE_SPECIFIC_PREFIX: &str = "AS_";
pub const AS_FILTER_STATUS_KEY: &str = "AS_FilterStatus";
pub const RAW_RMS_MAPPING_QUALITY_DEPRECATED: &str = "RAW_MQ";
pub const MAPPING_QUALITY_DEPTH_DEPRECATED: &str = "MQ_DP";
pub const RAW_MAPPING_QUALITY_WITH_DEPTH_KEY: &str = "RAW_MQandDP";
pub const AS_RMS_MAPPING_QUALITY_KEY: &str = "AS_MQ";
pub const AS_RAW_RMS_MAPPING_QUALITY_KEY: &str = "AS_RAW_MQ";
pub const AS_CULPRIT_KEY: &str = "AS_culprit";
pub const AS_VQS_LOD_KEY: &str = "AS_VQSLOD";
pub const AS_VQS_SENS_KEY: &str = "AS_VQS_SENS";
pub const AS_YNG_STATUS_KEY: &str = "AS_YNG";
pub const ORIGINAL_AC_KEY: &str = "AC_Orig";
pub const ORIGINAL_AF_KEY: &str = "AF_Orig";
pub const ORIGINAL_AN_KEY: &str = "AN_Orig";
pub const AC_ADJUSTED_KEY: &str = "AC_adj";
pub const BASE_QUAL_RANK_SUM_KEY: &str = "BaseQRankSum";
pub const BASE_QUAL_HISTOGRAM_KEY: &str = "BQHIST";
pub const AS_BASE_QUAL_RANK_SUM_KEY: &str = "AS_BaseQRankSum";
pub const AS_RAW_BASE_QUAL_RANK_SUM_KEY: &str = "AS_RAW_BaseQRankSum";
pub const GENOTYPE_AND_VALIDATE_STATUS_KEY: &str = "callStatus";
pub const CLIPPING_RANK_SUM_KEY: &str = "ClippingRankSum";
pub const CULPRIT_KEY: &str = "culprit";
pub const ORIGINAL_DP_KEY: &str = "DP_Orig";
pub const DOWNSAMPLED_KEY: &str = "DS";
pub const EVENT_COUNT_IN_REGION_KEY: &str = "ECNT";
pub const EVENT_COUNT_IN_HAPLOTYPE_KEY: &str = "ECNTH";
pub const FISHER_STRAND_KEY: &str = "FS";
pub const AS_FISHER_STRAND_KEY: &str = "AS_FS";
pub const AS_SB_TABLE_KEY: &str = "AS_SB_TABLE";
pub const AS_SBP_TABLE_KEY: &str = "AS_SBP_TABLE";
pub const POSSIBLE_FP_ADJACENT_TP_KEY: &str = "SUSP_NOISY_ADJACENT_TP_VARIANT";
pub const SB_TABLE_KEY: &str = "SB_TABLE";
pub const GQ_MEAN_KEY: &str = "GQ_MEAN";
pub const GQ_STDEV_KEY: &str = "GQ_STDDEV";
pub const HAPLOTYPE_SCORE_KEY: &str = "HaplotypeScore";
pub const HI_CONF_DENOVO_KEY: &str = "hiConfDeNovo";
pub const TRANSMITTED_SINGLETON: &str = "transmittedSingleton";
pub const NON_TRANSMITTED_SINGLETON: &str = "nonTransmittedSingleton";
pub const INTERVAL_GC_CONTENT_KEY: &str = "IGC";
pub const INBREEDING_COEFFICIENT_KEY: &str = "InbreedingCoeff";
pub const AS_INBREEDING_COEFFICIENT_KEY: &str = "AS_InbreedingCoeff";
pub const EXCESS_HET_KEY: &str = "ExcessHet";
pub const RAW_GENOTYPE_COUNT_KEY: &str = "RAW_GT_COUNT";
pub const LIKELIHOOD_RANK_SUM_KEY: &str = "LikelihoodRankSum";
pub const LO_CONF_DENOVO_KEY: &str = "loConfDeNovo";
pub const MLE_ALLELE_COUNT_KEY: &str = "MLEAC";
pub const MLE_ALLELE_FREQUENCY_KEY: &str = "MLEAF";
pub const MAP_QUAL_RANK_SUM_KEY: &str = "MQRankSum";
pub const RAW_MAP_QUAL_RANK_SUM_KEY: &str = "RAW_MQRankSum";
pub const AS_MAP_QUAL_RANK_SUM_KEY: &str = "AS_MQRankSum";
pub const AS_RAW_MAP_QUAL_RANK_SUM_KEY: &str = "AS_RAW_MQRankSum";
pub const NOCALL_CHROM_KEY: &str = "NCC";
pub const NUMBER_OF_DISCOVERED_ALLELES_KEY: &str = "NDA";
pub const NEGATIVE_LABEL_KEY: &str = "NEGATIVE_TRAIN_SITE";
pub const GENOTYPE_PRIOR_KEY: &str = "PG";
pub const POSITIVE_LABEL_KEY: &str = "POSITIVE_TRAIN_SITE";
pub const QUAL_BY_DEPTH_KEY: &str = "QD";
pub const AS_QUAL_BY_DEPTH_KEY: &str = "AS_QD";
pub const AS_QUAL_KEY: &str = "AS_QUAL";
pub const RAW_QUAL_APPROX_KEY: &str = "QUALapprox";
pub const AS_RAW_QUAL_APPROX_KEY: &str = "AS_QUALapprox";
pub const VARIANT_DEPTH_KEY: &str = "VarDP";
pub const AS_VARIANT_DEPTH_KEY: &str = "AS_VarDP";
pub const AS_ALT_ALLELE_DEPTH_KEY: &str = "AS_AltDP";
pub const READ_POS_RANK_SUM_KEY: &str = "ReadPosRankSum";
pub const AS_READ_POS_RANK_SUM_KEY: &str = "AS_ReadPosRankSum";
pub const AS_RAW_READ_POS_RANK_SUM_KEY: &str = "AS_RAW_ReadPosRankSum";
pub const REPEATS_PER_ALLELE_KEY: &str = "RPA";
pub const REPEAT_UNIT_KEY: &str = "RU";
pub const SAMPLE_LIST_KEY: &str = "Samples";
pub const STRAND_ODDS_RATIO_KEY: &str = "SOR";
pub const AS_STRAND_ODDS_RATIO_KEY: &str = "AS_SOR";
pub const AS_STRAND_ODDS_RATIO_PROB_KEY: &str = "AS_SORP";
pub const STR_PRESENT_KEY: &str = "STR";
pub const VQS_LOD_KEY: &str = "VQSLOD";
pub const CNN_1D_KEY: &str = "CNN_1D";
pub const CNN_2D_KEY: &str = "CNN_2D";
pub const F1R2_KEY: &str = "F1R2";
pub const F2R1_KEY: &str = "F2R1";
pub const TREE_SCORE: &str = "TREE_SCORE";
pub const SOMATIC_QUALITY_KEY: &str = "SQ";
pub const TUMOR_LOG_10_ODDS_KEY: &str = "TLOD";
pub const NORMAL_LOG_10_ODDS_KEY: &str = "NLOD";
pub const IN_PON_KEY: &str = "PON";
pub const NORMAL_ARTIFACT_LOG_10_ODDS_KEY: &str = "NALOD";
pub const POPULATION_AF_KEY: &str = "POPAF";
pub const GERMLINE_QUAL_KEY: &str = "GERMQ";
pub const SEQUENCING_QUAL_KEY: &str = "SEQQ";
pub const POLYMERASE_SLIPPAGE_QUAL_KEY: &str = "STRQ";
pub const STRAND_QUAL_KEY: &str = "STRANDQ";
pub const CONTAMINATION_QUAL_KEY: &str = "CONTQ";
pub const READ_ORIENTATION_QUAL_KEY: &str = "ROQ";
pub const ORIGINAL_CONTIG_MISMATCH_KEY: &str = "OCM";
pub const N_COUNT_KEY: &str = "NCount";
pub const AS_UNIQUE_ALT_READ_SET_COUNT_KEY: &str = "AS_UNIQ_ALT_READ_COUNT";
pub const MEDIAN_BASE_QUALITY_KEY: &str = "MBQ";
pub const MEDIAN_MAPPING_QUALITY_KEY: &str = "MMQ";
pub const MEDIAN_FRAGMENT_LENGTH_KEY: &str = "MFRL";
pub const MEDIAN_READ_POSITON_KEY: &str = "MPOS";
pub const UNITIG_SIZES_KEY: &str = "UNITIGS";
pub const ALIGNMENT_SCORE_DIFFERENCE_KEY: &str = "ALIGN_DIFF";
pub const JOINT_ALIGNMENT_COUNT_KEY: &str = "NALIGNS";
pub const REFERENCE_BASES_KEY: &str = "REF_BASES";
pub const UNCONVERTED_BASE_COVERAGE_KEY: &str = "UNCONVERTED_BASE_COV";
pub const CONVERTED_BASE_COVERAGE_KEY: &str = "CONVERTED_BASE_COV";
pub const METHYLATION_REFERENCE_CONTEXT_KEY: &str = "REFERENCE_CONTEXT";
pub const ALLELE_BALANCE_KEY: &str = "AB";
pub const JOINT_LIKELIHOOD_TAG_NAME: &str = "JL";
pub const JOINT_POSTERIOR_TAG_NAME: &str = "JP";
pub const MIN_DP_FORMAT_KEY: &str = "MIN_DP";
pub const MAPPING_QUALITY_ZERO_BY_SAMPLE_KEY: &str = "MQ0";
pub const HAPLOTYPE_CALLER_PHASING_GT_KEY: &str = "PGT";
pub const HAPLOTYPE_CALLER_PHASING_ID_KEY: &str = "PID";
pub const PHRED_SCALED_POSTERIORS_KEY: &str = "PP";
pub const REFERENCE_GENOTYPE_QUALITY: &str = "RGQ";
pub const STRAND_COUNT_BY_SAMPLE_KEY: &str = "SAC";
pub const STRAND_BIAS_BY_SAMPLE_KEY: &str = "SB";
pub const FEATURIZED_READ_SETS_KEY: &str = "FRS";
pub const FEATURIZED_READ_SETS_COUNTS_KEY: &str = "FRSCNT";
pub const HAPLOTYPE_EQUIVALENCE_COUNTS_KEY: &str = "HEC";
pub const HAPLOTYPE_COMPLEXITY_KEY: &str = "HAPCOMP";
pub const HAPLOTYPE_DOMINANCE_KEY: &str = "HAPDOM";
pub const HAPLOTYPES_BEFORE_FILTERING_KEY: &str = "ASSEMBLED_HAPS";
pub const HAPLOTYPES_FILTERED_KEY: &str = "FILTERED_HAPS";
pub const TRANSMISSION_PROBABILITY_KEY: &str = "TP";
pub const FRAGMENT_ALLELE_DEPTHS: &str = "FAD";
pub const FLOW_INDEL_CLASSIFY: &str = "X_IC";
pub const FLOW_INDEL_LENGTH: &str = "X_IL";
pub const FLOW_HMER_INDEL_LENGTH: &str = "X_HIL";
pub const FLOW_HMER_INDEL_NUC: &str = "X_HIN";
pub const FLOW_LEFT_MOTIF: &str = "X_LM";
pub const FLOW_RIGHT_MOTIF: &str = "X_RM";
pub const FLOW_GC_CONTENT: &str = "X_GCC";
pub const FLOW_CYCLESKIP_STATUS: &str = "X_CSS";
pub const FLOW_VARIANT_TYPE: &str = "VARIANT_TYPE";
pub const ALLELE_FRACTION_KEY: &str = "AF";
pub const EXT_COLLAPSED_KEY: &str = "XC";
pub const CLUSTERED_EVENTS_FILTER_NAME: &str = "clustered_events";
pub const GERMLINE_RISK_FILTER_NAME: &str = "germline";
pub const LOW_QUAL_FILTER_NAME: &str = "LowQual";
pub const ALIGNMENT_ARTIFACT_FILTER_NAME: &str = "alignment";
pub const PON_FILTER_NAME: &str = "panel_of_normals";
pub const POLYMERASE_SLIPPAGE: &str = "slippage";
pub const TUMOR_EVIDENCE_FILTER_NAME: &str = "weak_evidence";
pub const MULTIALLELIC_FILTER_NAME: &str = "multiallelic";
pub const STRAND_ARTIFACT_FILTER_NAME: &str = "strand_bias";
pub const DUPLICATED_EVIDENCE_FILTER_NAME: &str = "duplicate";
pub const ARTIFACT_IN_NORMAL_FILTER_NAME: &str = "normal_artifact";
pub const MEDIAN_BASE_QUALITY_FILTER_NAME: &str = "base_qual";
pub const MEDIAN_MAPPING_QUALITY_FILTER_NAME: &str = "map_qual";
pub const MEDIAN_FRAGMENT_LENGTH_DIFFERENCE_FILTER_NAME: &str = "fragment";
pub const READ_POSITION_FILTER_NAME: &str = "position";
pub const CONTAMINATION_FILTER_NAME: &str = "contamination";
pub const READ_ORIENTATION_ARTIFACT_FILTER_NAME: &str = "orientation";
pub const BAD_HAPLOTYPE_FILTER_NAME: &str = "haplotype";
pub const STRICT_STRAND_BIAS_FILTER_NAME: &str = "strict_strand";
pub const N_RATIO_FILTER_NAME: &str = "n_ratio";
pub const ALLELE_FRACTION_FILTER_NAME: &str = "low_allele_frac";
pub const POSSIBLE_NUMT_FILTER_NAME: &str = "possible_numt";
pub const LOW_HET_FILTER_NAME: &str = "mt_many_low_hets";
pub const FAIL: &str = "FAIL";
pub const MUTECT_FILTER_NAMES: &[&str] = &[
    "PASS", POLYMERASE_SLIPPAGE, PON_FILTER_NAME, CLUSTERED_EVENTS_FILTER_NAME,
    TUMOR_EVIDENCE_FILTER_NAME, GERMLINE_RISK_FILTER_NAME, MULTIALLELIC_FILTER_NAME,
    STRAND_ARTIFACT_FILTER_NAME, ARTIFACT_IN_NORMAL_FILTER_NAME, MEDIAN_BASE_QUALITY_FILTER_NAME,
    MEDIAN_MAPPING_QUALITY_FILTER_NAME, MEDIAN_FRAGMENT_LENGTH_DIFFERENCE_FILTER_NAME,
    READ_POSITION_FILTER_NAME, CONTAMINATION_FILTER_NAME, DUPLICATED_EVIDENCE_FILTER_NAME,
    READ_ORIENTATION_ARTIFACT_FILTER_NAME, BAD_HAPLOTYPE_FILTER_NAME, STRICT_STRAND_BIAS_FILTER_NAME,
    N_RATIO_FILTER_NAME, ALLELE_FRACTION_FILTER_NAME, POSSIBLE_NUMT_FILTER_NAME, FAIL,
];
pub const MUTECT_AS_FILTER_NAMES: &[&str] = &[AS_FILTER_STATUS_KEY];
pub const SITE_LEVEL_FILTERS: &str = "SITE";
pub const SNP: &str = "SNP";
pub const INDEL: &str = "INDEL";
pub const EXCESS_ALLELES: &str = "EXCESS_ALLELES";
pub const NO_HQ_GENOTYPES: &str = "NO_HQ_GENOTYPES";
pub const NAY_FROM_YNG: &str = "NAY";
pub const VQSR_FAILURE_PREFIX: &str = "low_VQSLOD_";
pub const VQSR_FAILURE_SNP: &str = "low_VQSLOD_SNP";
pub const VQSR_FAILURE_INDEL: &str = "low_VQSLOD_INDEL";
pub const VQS_SENS_FAILURE_PREFIX: &str = "high_VQS_SENS_";
pub const VQS_SENS_FAILURE_SNP: &str = "high_VQS_SENS_SNP";
pub const VQS_SENS_FAILURE_INDEL: &str = "high_VQS_SENS_INDEL";
pub const SYMBOLIC_ALLELE_DEFINITION_HEADER_TAG: &str = "ALT";
pub const NON_REF_SYMBOLIC_ALLELE_NAME: &str = "NON_REF";
pub const SPANNING_DELETION_SYMBOLIC_ALLELE_NAME_DEPRECATED: &str = "*:DEL";
pub const ALLELE_SPECIFIC_ANNOTATION_PREFIX: &str = "AS";
pub const PSEUDO_DEPTH_KEY: &str = "DD";
pub const PSEUDO_FRACTION_KEY: &str = "DF";

/// Pinned HTSJDK alleles, owned by a single traversal. Both constants must
/// come from the class loader of the variant reader.
#[cfg(feature = "htsjdk-jni")]
pub struct SpanningDeletionAlleles<'j> {
    span_del: jni::objects::JObject<'j>,
    deprecated: jni::objects::JObject<'j>,
}

#[cfg(feature = "htsjdk-jni")]
impl<'j> SpanningDeletionAlleles<'j> {
    pub fn new(
        env: &mut jni::JNIEnv<'j>,
        allele_class: &jni::objects::JClass,
    ) -> jni::errors::Result<Self> {
        let span_del = env
            .get_static_field(
                allele_class,
                "SPAN_DEL",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;
        let symbol = env.new_string(format!(
            "<{SPANNING_DELETION_SYMBOLIC_ALLELE_NAME_DEPRECATED}>"
        ))?;
        let deprecated = env
            .call_static_method(
                allele_class,
                "create",
                "(Ljava/lang/String;Z)Lhtsjdk/variant/variantcontext/Allele;",
                &[(&symbol).into(), false.into()],
            )?
            .l()?;
        Ok(Self {
            span_del,
            deprecated,
        })
    }

    #[allow(non_snake_case)]
    pub fn isSpanningDeletion(
        &self,
        env: &mut jni::JNIEnv,
        allele: &jni::objects::JObject,
    ) -> jni::errors::Result<bool> {
        Ok(env
            .call_method(
                allele,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[(&self.span_del).into()],
            )?
            .z()?
            || env
                .call_method(
                    allele,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[(&self.deprecated).into()],
                )?
                .z()?)
    }
}

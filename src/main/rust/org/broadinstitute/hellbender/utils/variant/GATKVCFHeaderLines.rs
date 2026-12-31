//! Metadata registry for local variant walkers and HaplotypeCaller.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_vcf_constants::{LOW_HET_FILTER_NAME, POSSIBLE_NUMT_FILTER_NAME},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::vcf::VCFFilterHeaderLine;

pub(crate) fn getFilterLine(name: &str) -> HtsResult<VCFFilterHeaderLine> {
    let description = match name {
        crate::gatk_vcf_constants::ALIGNMENT_ARTIFACT_FILTER_NAME => "Alignment artifact",
        crate::gatk_vcf_constants::LOW_QUAL_FILTER_NAME => "Low quality",
        LOW_HET_FILTER_NAME => "All low heteroplasmy sites are filtered when at least x low het sites pass all other filters",
        POSSIBLE_NUMT_FILTER_NAME => "Allele depth is below expected coverage of NuMT in autosome",
        _ => return Err(internal(format!("Missing GATK filter definition for {name}"))),
    };
    VCFFilterHeaderLine::new(name, description).map_err(internal)
}

// VariantAnnotator INFO definitions from GATKVCFHeaderLines.
pub(crate) fn getInfoLine(name: &str) -> HtsResult<ruhtsjdk::htsjdk::variant::vcf::VCFInfoHeaderLine> {
    use crate::gatk_vcf_constants::{HI_CONF_DENOVO_KEY, LO_CONF_DENOVO_KEY, TRANSMITTED_SINGLETON, NON_TRANSMITTED_SINGLETON};
    use ruhtsjdk::htsjdk::variant::vcf::{VCFHeaderLineType, VCFInfoHeaderLine};
    use crate::gatk_vcf_constants::{GQ_MEAN_KEY, GQ_STDEV_KEY, NOCALL_CHROM_KEY, REFERENCE_BASES_KEY, SAMPLE_LIST_KEY};
    use ruhtsjdk::htsjdk::variant::vcf::VCFHeaderLineCount;
    use crate::gatk_vcf_constants::{
        FLOW_INDEL_CLASSIFY, FLOW_INDEL_LENGTH, FLOW_GC_CONTENT, FLOW_LEFT_MOTIF,
        FLOW_RIGHT_MOTIF, FLOW_HMER_INDEL_LENGTH, FLOW_HMER_INDEL_NUC, FLOW_CYCLESKIP_STATUS,
        FLOW_VARIANT_TYPE, AS_SB_TABLE_KEY, MEDIAN_BASE_QUALITY_KEY, MEDIAN_FRAGMENT_LENGTH_KEY,
        MEDIAN_MAPPING_QUALITY_KEY, MEDIAN_READ_POSITON_KEY, STR_PRESENT_KEY, REPEAT_UNIT_KEY,
        REPEATS_PER_ALLELE_KEY,
        HAPLOTYPE_EQUIVALENCE_COUNTS_KEY, HAPLOTYPE_COMPLEXITY_KEY, HAPLOTYPE_DOMINANCE_KEY,
        HAPLOTYPES_BEFORE_FILTERING_KEY, HAPLOTYPES_FILTERED_KEY,
        BASE_QUAL_HISTOGRAM_KEY, N_COUNT_KEY,
        CLIPPING_RANK_SUM_KEY, LIKELIHOOD_RANK_SUM_KEY,
        AS_UNIQUE_ALT_READ_SET_COUNT_KEY, ORIGINAL_CONTIG_MISMATCH_KEY,
    };
    let description = match name {
        crate::gatk_vcf_constants::NORMAL_LOG_10_ODDS_KEY => return VCFInfoHeaderLine::new(
            name, VCFHeaderLineCount::A, VCFHeaderLineType::Float,
            "Normal log 10 likelihood ratio of diploid het or hom alt genotypes",
        ).map_err(internal),
        crate::gatk_vcf_constants::TUMOR_LOG_10_ODDS_KEY => return VCFInfoHeaderLine::new(
            name, VCFHeaderLineCount::A, VCFHeaderLineType::Float,
            "Log 10 likelihood ratio score of variant existing versus not existing",
        ).map_err(internal),
        crate::gatk_vcf_constants::NORMAL_ARTIFACT_LOG_10_ODDS_KEY => return VCFInfoHeaderLine::new(
            name, VCFHeaderLineCount::A, VCFHeaderLineType::Float,
            "Log 10 odds of artifact in normal with same allele fraction as tumor",
        ).map_err(internal),
        crate::gatk_vcf_constants::EVENT_COUNT_IN_REGION_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Integer,
            "Number of potential somatic events in the assembly region",
        ).map_err(internal),
        crate::gatk_vcf_constants::EVENT_COUNT_IN_HAPLOTYPE_KEY => return VCFInfoHeaderLine::new(
            name, VCFHeaderLineCount::A, VCFHeaderLineType::Integer,
            "Number of somatic events in best supporting haplotype for each alt allele",
        ).map_err(internal),
        crate::gatk_vcf_constants::IN_PON_KEY => return VCFInfoHeaderLine::new(
            name, 0, VCFHeaderLineType::Flag,
            "site found in panel of normals",
        ).map_err(internal),
        crate::gatk_vcf_constants::POPULATION_AF_KEY => return VCFInfoHeaderLine::new(
            name, VCFHeaderLineCount::A, VCFHeaderLineType::Float,
            "negative log 10 population allele frequencies of alt alleles",
        ).map_err(internal),
        crate::gatk_vcf_constants::GERMLINE_QUAL_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Integer,
            "Phred-scaled quality that alt alleles are not germline variants",
        ).map_err(internal),
        crate::gatk_vcf_constants::CONTAMINATION_QUAL_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Float,
            "Phred-scaled qualities that alt allele are not due to contamination",
        ).map_err(internal),
        crate::gatk_vcf_constants::SEQUENCING_QUAL_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Integer,
            "Phred-scaled quality that alt alleles are not sequencing errors",
        ).map_err(internal),
        crate::gatk_vcf_constants::POLYMERASE_SLIPPAGE_QUAL_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Integer,
            "Phred-scaled quality that alt alleles in STRs are not polymerase slippage errors",
        ).map_err(internal),
        crate::gatk_vcf_constants::READ_ORIENTATION_QUAL_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Float,
            "Phred-scaled qualities that alt allele are not due to read orientation artifact",
        ).map_err(internal),
        crate::gatk_vcf_constants::STRAND_QUAL_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Integer,
            "Phred-scaled quality of strand bias artifact",
        ).map_err(internal),
        crate::gatk_vcf_constants::UNITIG_SIZES_KEY => return VCFInfoHeaderLine::new(name,
            VCFHeaderLineCount::UNBOUNDED, VCFHeaderLineType::Integer, "Sizes of reassembled unitigs").map_err(internal),
        crate::gatk_vcf_constants::JOINT_ALIGNMENT_COUNT_KEY => return VCFInfoHeaderLine::new(name, 1,
            VCFHeaderLineType::Integer, "Number of joint alignments").map_err(internal),
        crate::gatk_vcf_constants::ALIGNMENT_SCORE_DIFFERENCE_KEY => return VCFInfoHeaderLine::new(name, 1,
            VCFHeaderLineType::Integer, "Difference in alignment score between best and next-best alignment").map_err(internal),
        CLIPPING_RANK_SUM_KEY => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Float,
            "Z-score From Wilcoxon rank sum test of Alt vs. Ref number of hard clipped bases").map_err(internal),
        LIKELIHOOD_RANK_SUM_KEY => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Float,
            "Z-score from Wilcoxon rank sum test of Alt Vs. Ref haplotype likelihoods").map_err(internal),
        ORIGINAL_CONTIG_MISMATCH_KEY => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Integer,
            "Number of alt reads whose original alignment doesn't match the current contig.").map_err(internal),
        AS_UNIQUE_ALT_READ_SET_COUNT_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::Integer,
            "Number of reads with unique start and mate end positions for each alt at a variant site").map_err(internal),
        crate::gatk_vcf_constants::MLE_ALLELE_COUNT_KEY => return VCFInfoHeaderLine::new(
            name, VCFHeaderLineCount::A, VCFHeaderLineType::Integer,
            "Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed",
        ).map_err(internal),
        crate::gatk_vcf_constants::MLE_ALLELE_FREQUENCY_KEY => return VCFInfoHeaderLine::new(
            name, VCFHeaderLineCount::A, VCFHeaderLineType::Float,
            "Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed",
        ).map_err(internal),
        crate::gatk_vcf_constants::NUMBER_OF_DISCOVERED_ALLELES_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Integer,
            "Number of alternate alleles discovered (but not necessarily genotyped) at this site",
        ).map_err(internal),
        crate::gatk_vcf_constants::GENOTYPE_PRIOR_KEY => return VCFInfoHeaderLine::new(
            name, VCFHeaderLineCount::G, VCFHeaderLineType::Integer,
            "Genotype Likelihood Prior",
        ).map_err(internal),
        crate::gatk_vcf_constants::EXT_COLLAPSED_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Integer,
            "Indicates longer hmer collapsing took place (this is a flow-based specific tag)",
        ).map_err(internal),
        crate::gatk_vcf_constants::POSSIBLE_FP_ADJACENT_TP_KEY => return VCFInfoHeaderLine::new(
            name, 1, VCFHeaderLineType::Flag,
            "Indicates a locus where false positive allele might be affecting a true positive allele",
        ).map_err(internal),
        FLOW_INDEL_CLASSIFY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::String, "Flow: indel class: ins, del, NA").map_err(internal),
        FLOW_INDEL_LENGTH => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::Integer, "Flow: length of indel").map_err(internal),
        FLOW_GC_CONTENT => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Float, "Flow: percentage of G or C in the window around hmer").map_err(internal),
        FLOW_HMER_INDEL_LENGTH => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::Integer, "Flow: length of the hmer indel, if so").map_err(internal),
        FLOW_HMER_INDEL_NUC => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::String, "Flow: nucleotide of the hmer indel, if so").map_err(internal),
        FLOW_LEFT_MOTIF => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::String, "Flow: motif to the left of the indel").map_err(internal),
        FLOW_RIGHT_MOTIF => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::String, "Flow: motif to the right of the indel").map_err(internal),
        FLOW_CYCLESKIP_STATUS => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::String, "Flow: cycle skip status: cycle-skip, possible-cycle-skip, non-skip").map_err(internal),
        FLOW_VARIANT_TYPE => "Flow: type of variant: SNP/NON-H-INDEL/H-INDEL",
        BASE_QUAL_HISTOGRAM_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::Integer, "Base quality counts for each allele represented sparsely as alternating entries of qualities and counts for each allele.For example [10,1,0,20,0,1] means one ref base with quality 10 and one alt base with quality 20.").map_err(internal),
        N_COUNT_KEY => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Integer, "Count of N bases in the pileup").map_err(internal),
        HAPLOTYPE_EQUIVALENCE_COUNTS_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::UNBOUNDED, VCFHeaderLineType::Integer, "Counts of support for haplotype groups excluding difference at the site in question.").map_err(internal),
        HAPLOTYPE_COMPLEXITY_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::Integer, "Edit distances of each alt allele's most common supporting haplotype from closest germline haplotype, excluding differences at the site in question.").map_err(internal),
        HAPLOTYPE_DOMINANCE_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::Float, "For each alt allele, fraction of read support that best fits the most-supported haplotype containing the allele").map_err(internal),
        HAPLOTYPES_BEFORE_FILTERING_KEY => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Integer, "Haplotypes detected by the assembly region before haplotype filtering is applied").map_err(internal),
        HAPLOTYPES_FILTERED_KEY => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Integer, "Haplotypes filtered out by the haplotype filtering code").map_err(internal),
        AS_SB_TABLE_KEY => "Allele-specific forward/reverse read counts for strand bias tests. Includes the reference and alleles separated by |.",
        STR_PRESENT_KEY => return VCFInfoHeaderLine::new(name, 0, VCFHeaderLineType::Flag, "Variant is a short tandem repeat").map_err(internal),
        REPEAT_UNIT_KEY => "Tandem repeat unit (bases)",
        REPEATS_PER_ALLELE_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::R, VCFHeaderLineType::Integer, "Number of times tandem repeat unit is repeated, for each allele (including reference)").map_err(internal),
        MEDIAN_BASE_QUALITY_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::R, VCFHeaderLineType::Integer, "median base quality by allele").map_err(internal),
        MEDIAN_FRAGMENT_LENGTH_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::R, VCFHeaderLineType::Integer, "median fragment length by allele").map_err(internal),
        MEDIAN_MAPPING_QUALITY_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::R, VCFHeaderLineType::Integer, "median mapping quality by allele").map_err(internal),
        MEDIAN_READ_POSITON_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::Integer, "median distance from end of read").map_err(internal),
        NOCALL_CHROM_KEY => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Integer, "Number of no-called samples").map_err(internal),
        GQ_MEAN_KEY => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Float, "Mean of all GQ values").map_err(internal),
        GQ_STDEV_KEY => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Float, "Standard deviation of all GQ values").map_err(internal),
        SAMPLE_LIST_KEY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::UNBOUNDED, VCFHeaderLineType::String, "List of polymorphic samples").map_err(internal),
        REFERENCE_BASES_KEY => "local reference bases.",
        HI_CONF_DENOVO_KEY => "High confidence possible de novo mutation (GQ >= 20 for all trio members)=[comma-delimited list of child samples]",
        LO_CONF_DENOVO_KEY => "Low confidence possible de novo mutation (GQ >= 10 for child, GQ > 0 for parents)=[comma-delimited list of child samples]",
        TRANSMITTED_SINGLETON => "Possible transmitted singleton (site with AC=2 from parent and child). Parent ID is listed.",
        NON_TRANSMITTED_SINGLETON => "Possible non transmitted singleton (site with AC=1 in just one parent). Parent ID is listed.",
        _ => return Err(internal(format!("Missing GATK INFO definition for {name}"))),
    };
    VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::String, description).map_err(internal)
}

pub(crate) fn getFormatLine(name: &str) -> HtsResult<ruhtsjdk::htsjdk::variant::vcf::VCFFormatHeaderLine> {
    use crate::gatk_vcf_constants::{F1R2_KEY, F2R1_KEY, FRAGMENT_ALLELE_DEPTHS, STRAND_BIAS_BY_SAMPLE_KEY};
    use ruhtsjdk::htsjdk::variant::vcf::{VCFFormatHeaderLine, VCFHeaderLineCount, VCFHeaderLineType, VCFHeaderLineType::Integer};
    let description = match name {
        crate::gatk_vcf_constants::ALLELE_FRACTION_KEY => return VCFFormatHeaderLine::new(
            name, VCFHeaderLineCount::A, VCFHeaderLineType::Float,
            "Allele fractions of alternate alleles in the tumor",
        ).map_err(internal),
        crate::gatk_vcf_constants::TUMOR_LOG_10_ODDS_KEY => return VCFFormatHeaderLine::new(
            name, VCFHeaderLineCount::A, VCFHeaderLineType::Float,
            "Log 10 likelihood ratio score of variant existing versus not existing",
        ).map_err(internal),
        crate::gatk_vcf_constants::HAPLOTYPE_CALLER_PHASING_ID_KEY => return VCFFormatHeaderLine::new(
            name, 1, VCFHeaderLineType::String,
            "Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group",
        ).map_err(internal),
        crate::gatk_vcf_constants::HAPLOTYPE_CALLER_PHASING_GT_KEY => return VCFFormatHeaderLine::new(
            name, 1, VCFHeaderLineType::String,
            "Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles",
        ).map_err(internal),
        crate::gatk_vcf_constants::PHRED_SCALED_POSTERIORS_KEY => return VCFFormatHeaderLine::new(
            name, VCFHeaderLineCount::G, VCFHeaderLineType::Integer,
            "Phred-scaled Posterior Genotype Probabilities",
        ).map_err(internal),
        F1R2_KEY => "Count of reads in F1R2 pair orientation supporting each allele",
        F2R1_KEY => "Count of reads in F2R1 pair orientation supporting each allele",
        FRAGMENT_ALLELE_DEPTHS => "Count of fragments supporting each allele.",
        STRAND_BIAS_BY_SAMPLE_KEY => return VCFFormatHeaderLine::new(name, 4, Integer,
            "Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.").map_err(internal),
        _ => return Err(internal(format!("Missing GATK FORMAT definition for {name}"))),
    };
    VCFFormatHeaderLine::new(name, VCFHeaderLineCount::R, Integer, description).map_err(internal)
}

pub(crate) fn getEquivalentFormatHeaderLine(
    infoFieldKey: &str,
) -> HtsResult<ruhtsjdk::htsjdk::variant::vcf::VCFFormatHeaderLine> {
    use ruhtsjdk::htsjdk::variant::vcf::VCFFormatHeaderLine;
    let info = getInfoLine(infoFieldKey)?;
    if info.isFixedCount() {
        VCFFormatHeaderLine::new(info.getID(), info.getCount().map_err(internal)?,
            info.getType(), info.getDescription()).map_err(internal)
    } else {
        VCFFormatHeaderLine::new(info.getID(), info.getCountType(),
            info.getType(), info.getDescription()).map_err(internal)
    }
}

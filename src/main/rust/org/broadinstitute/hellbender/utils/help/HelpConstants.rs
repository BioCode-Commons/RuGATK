/// `HelpConstants.GATK_MAIN_SITE`.
pub const GATK_MAIN_SITE: &str = "https://software.broadinstitute.org/gatk/";

pub const DOC_CAT_CNV: &str = "Copy Number Variant Discovery";
pub const DOC_CAT_CNV_SUMMARY: &str =
    "Tools that analyze read coverage to detect copy number variants.";

pub const DOC_CAT_COVERAGE_ANALYSIS: &str = "Coverage Analysis";
pub const DOC_CAT_COVERAGE_ANALYSIS_SUMMARY: &str =
    "Tools that count coverage, e.g. depth per allele";

pub const DOC_CAT_SHORT_FLOW_BASED: &str = "Flow Based Tools";
pub const DOC_CAT_SHORT_FLOW_BASED_SUMMARY: &str =
    "Tools designed specifically to operate on flow based data";

pub const DOC_CAT_METAGENOMICS: &str = "Metagenomics";
pub const DOC_CAT_METAGENOMICS_SUMMARY: &str = "Tools that perform metagenomic analysis, e.g. microbial community composition and pathogen detection";

pub const DOC_CAT_METHYLATION_DISCOVERY: &str = "Methylation-Specific Tools";
pub const DOC_CAT_METHYLATION_DISCOVERY_SUMMARY: &str = "Tools that perform methylation calling, processing bisulfite sequenced, methylation-aware aligned BAM";

pub const DOC_CAT_SHORT_VARIANT_DISCOVERY: &str = "Short Variant Discovery";
pub const DOC_CAT_SHORT_VARIANT_DISCOVERY_SUMMARY: &str =
    "Tools that perform variant calling and genotyping for short variants (SNPs, SNVs and Indels)";

pub const DOC_CAT_SV_DISCOVERY: &str = "Structural Variant Discovery";
pub const DOC_CAT_SV_DISCOVERY_SUMMARY: &str = "Tools that detect structural variants";

pub const DOC_CAT_ANNOTATORS: &str = "Variant Annotations";
pub const DOC_CAT_FLOW_ANNOTATORS: &str = "Flow Annotations";
pub const DOC_CAT_READFILTERS: &str = "Read Filters";
pub const DOC_CAT_EXAMPLE: &str = "Example Tools";
pub const DOC_CAT_TEST: &str = "Test Tools";
pub const DOC_CAT_TEST_SUMMARY: &str = "Tools for internal test purposes";

/// Match the explicit membership of HelpConstants.getSuperCategoryMap.
#[allow(non_snake_case)]
pub fn getSuperCategoryProperty(groupName: &str) -> &'static str {
    use crate::copy_number_program_group::CopyNumberProgramGroup;
    use crate::coverage_analysis_program_group::CoverageAnalysisProgramGroup;
    use crate::metagenomics_program_group::MetagenomicsProgramGroup;
    use crate::short_variant_discovery_program_group::ShortVariantDiscoveryProgramGroup;
    use crate::structural_variant_discovery_program_group::StructuralVariantDiscoveryProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::diagnostics_and_qc_program_group::DiagnosticsAndQCProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::intervals_manipulation_program_group::IntervalsManipulationProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::other_program_group::OtherProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::read_data_manipulation_program_group::ReadDataManipulationProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::reference_program_group::ReferenceProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::variant_evaluation_program_group::VariantEvaluationProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::variant_filtering_program_group::VariantFilteringProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::variant_manipulation_program_group::VariantManipulationProgramGroup;
    const TOOLS: &[&str] = &[
        CopyNumberProgramGroup::getName(),
        CoverageAnalysisProgramGroup::getName(),
        MetagenomicsProgramGroup::getName(),
        ShortVariantDiscoveryProgramGroup::getName(),
        StructuralVariantDiscoveryProgramGroup::getName(),
        DiagnosticsAndQCProgramGroup::getName(),
        IntervalsManipulationProgramGroup::getName(),
        OtherProgramGroup::getName(),
        ReadDataManipulationProgramGroup::getName(),
        ReferenceProgramGroup::getName(),
        VariantEvaluationProgramGroup::getName(),
        VariantFilteringProgramGroup::getName(),
        VariantManipulationProgramGroup::getName(),
    ];
    match groupName {
        DOC_CAT_ANNOTATORS | DOC_CAT_FLOW_ANNOTATORS | DOC_CAT_READFILTERS => "utilities",
        DOC_CAT_EXAMPLE | DOC_CAT_TEST => "exclude",
        _ if TOOLS.contains(&groupName) => "tools",
        _ => "other",
    }
}

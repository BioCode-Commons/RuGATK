//! Filter definitions used by local mitochondrial variant walkers.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_vcf_constants::{LOW_HET_FILTER_NAME, POSSIBLE_NUMT_FILTER_NAME},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::vcf::VCFFilterHeaderLine;

pub(crate) fn getFilterLine(name: &str) -> HtsResult<VCFFilterHeaderLine> {
    let description = match name {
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
    use crate::gatk_vcf_constants::{FLOW_INDEL_CLASSIFY, FLOW_INDEL_LENGTH, FLOW_GC_CONTENT};
    let description = match name {
        FLOW_INDEL_CLASSIFY => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::String, "Flow: indel class: ins, del, NA").map_err(internal),
        FLOW_INDEL_LENGTH => return VCFInfoHeaderLine::new(name, VCFHeaderLineCount::A, VCFHeaderLineType::Integer, "Flow: length of indel").map_err(internal),
        FLOW_GC_CONTENT => return VCFInfoHeaderLine::new(name, 1, VCFHeaderLineType::Float, "Flow: percentage of G or C in the window around hmer").map_err(internal),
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

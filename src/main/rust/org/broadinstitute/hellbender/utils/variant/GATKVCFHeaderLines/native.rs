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

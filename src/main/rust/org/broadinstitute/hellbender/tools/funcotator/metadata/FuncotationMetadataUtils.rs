//! XSV tables without typed VCF headers use Number=. and Type=String.
//! Their schema is constant for the lifetime of a source.
use super::{vcf_metadata::VcfFuncotationMetadata, HtsResult};
use crate::variant_walker_base_native::internal;
use ruhtsjdk::htsjdk::variant::vcf::{VCFHeaderLineCount, VCFHeaderLineType, VCFInfoHeaderLine};
const UNKNOWN_DESCRIPTION: &str = "Unknown";
pub(super) fn createWithUnknownAttributes(names: &[String]) -> HtsResult<VcfFuncotationMetadata> {
    let headers = names
        .iter()
        .map(|key| {
            VCFInfoHeaderLine::new(
                key,
                VCFHeaderLineCount::UNBOUNDED,
                VCFHeaderLineType::String,
                UNKNOWN_DESCRIPTION,
            )
            .map_err(internal)
        })
        .collect::<HtsResult<Vec<_>>>()?;
    Ok(VcfFuncotationMetadata::create(headers))
}

//! Information needed to interpret source annotation values.
use ruhtsjdk::htsjdk::variant::vcf::VCFInfoHeaderLine;

pub(super) trait FuncotationMetadata {
    fn retrieveHeaderInfo(&self, field_name: &str) -> Option<&VCFInfoHeaderLine>;
    fn retrieveAllHeaderInfo(&self) -> &[VCFInfoHeaderLine];
}

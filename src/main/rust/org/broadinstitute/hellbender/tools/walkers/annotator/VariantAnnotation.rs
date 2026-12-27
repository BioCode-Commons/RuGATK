//! Shared VCF header declarations for annotations.
use crate::{failure::HtsResult, gatk_vcf_header_lines_native::{getFormatLine, getInfoLine}};
use ruhtsjdk::htsjdk::variant::vcf::SupportedHeaderLineType;
use super::Line;

// Genotype annotations override the default INFO descriptions with FORMAT lines.
pub(crate) trait VariantAnnotation {
    fn getKeyNames(&self) -> &'static [&'static str];

    fn annotationType(&self) -> SupportedHeaderLineType {
        SupportedHeaderLineType::INFO
    }

    fn getDescriptions(&self) -> HtsResult<Vec<Line>> {
        self.getKeyNames().iter().map(|key| match self.annotationType() {
            SupportedHeaderLineType::INFO => getInfoLine(key).map(Line::from),
            SupportedHeaderLineType::FORMAT => getFormatLine(key).map(Line::from),
        }).collect()
    }
}

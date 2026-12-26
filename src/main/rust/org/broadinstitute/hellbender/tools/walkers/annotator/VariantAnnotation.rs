//! Shared VCF header declarations for annotations.
use crate::{failure::HtsResult, gatk_vcf_header_lines_native::getInfoLine};
use super::Line;

// Genotype annotations override the default INFO descriptions with FORMAT lines.
pub(super) trait VariantAnnotation {
    fn getKeyNames(&self) -> &'static [&'static str];

    fn getDescriptions(&self) -> HtsResult<Vec<Line>> {
        self.getKeyNames().iter().map(|key| getInfoLine(key).map(Line::from)).collect()
    }
}

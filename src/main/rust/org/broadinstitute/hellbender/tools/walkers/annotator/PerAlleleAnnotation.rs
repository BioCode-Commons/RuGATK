//! Shared INFO field selection and integer summaries. The VCF-only callers
//! preserve existing values. Library callers can supply their own integer slices.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::MEDIAN_MAPPING_QUALITY_KEY,
    genotype_gvcfs_header_native::GenotypeAnnotations,
};

#[path = "BaseQuality.rs"]
pub mod base_quality;
#[path = "FragmentLength.rs"]
pub mod fragment_length;
#[path = "ReadPosition.rs"]
pub mod read_position;

#[derive(Clone, Copy)]
pub enum PerAlleleAnnotation {
    BaseQuality,
    FragmentLength,
    MappingQuality,
    ReadPosition,
}

impl PerAlleleAnnotation {
    pub const fn getKeyNames(self) -> &'static [&'static str; 1] {
        const BASE_QUALITY: [&str; 1] = [base_quality::getVcfKey()];
        const FRAGMENT_LENGTH: [&str; 1] = [fragment_length::getVcfKey()];
        const READ_POSITION: [&str; 1] = [read_position::getVcfKey()];
        match self {
            Self::BaseQuality => &BASE_QUALITY,
            Self::FragmentLength => &FRAGMENT_LENGTH,
            Self::MappingQuality => &[MEDIAN_MAPPING_QUALITY_KEY],
            Self::ReadPosition => &READ_POSITION,
        }
    }

    pub const fn getVcfKey(self) -> &'static str {
        self.getKeyNames()[0]
    }

    /// Preserve descriptor order for both the header and each copied record.
    #[inline]
    pub(crate) fn selectedKeys(options: &GenotypeAnnotations) -> impl Iterator<Item = &'static str> {
        [
            (options.baseQuality, Self::BaseQuality.getVcfKey()),
            (options.fragmentLength, Self::FragmentLength.getVcfKey()),
            (options.mappingQuality, Self::MappingQuality.getVcfKey()),
            (options.readPosition, Self::ReadPosition.getVcfKey()),
        ].into_iter().filter_map(|(enabled, key)| enabled.then_some(key))
    }
}

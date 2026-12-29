//! Shared INFO field selection for VCF-only callers. These tools can
//! declare and preserve existing values without constructing read evidence.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::{
        MEDIAN_BASE_QUALITY_KEY, MEDIAN_FRAGMENT_LENGTH_KEY, MEDIAN_MAPPING_QUALITY_KEY,
        MEDIAN_READ_POSITON_KEY,
    },
    genotype_gvcfs_header_native::GenotypeAnnotations,
};

#[derive(Clone, Copy)]
pub enum PerAlleleAnnotation {
    BaseQuality,
    FragmentLength,
    MappingQuality,
    ReadPosition,
}

impl PerAlleleAnnotation {
    pub const fn getKeyNames(self) -> &'static [&'static str; 1] {
        match self {
            Self::BaseQuality => &[MEDIAN_BASE_QUALITY_KEY],
            Self::FragmentLength => &[MEDIAN_FRAGMENT_LENGTH_KEY],
            Self::MappingQuality => &[MEDIAN_MAPPING_QUALITY_KEY],
            Self::ReadPosition => &[MEDIAN_READ_POSITON_KEY],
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

//! Ordered raw keys for the native annotation engine. First is the
//! primary key; any following keys are removed together with it.
#![allow(non_snake_case)]
use crate::{gatk_vcf_constants::*, variant_annotator_engine_native::InfoFieldAnnotation};

impl InfoFieldAnnotation {
    pub(crate) fn getRawKeyNames(self) -> &'static [&'static str] {
        match self {
            Self::ASBaseQualityRankSumTest => &[AS_RAW_BASE_QUAL_RANK_SUM_KEY],
            Self::ASMappingQualityRankSumTest => &[AS_RAW_MAP_QUAL_RANK_SUM_KEY],
            Self::ASReadPosRankSumTest => &[AS_RAW_READ_POS_RANK_SUM_KEY],
            Self::ASFisherStrand | Self::ASStrandOddsRatio => &[AS_SB_TABLE_KEY],
            Self::ASRMSMappingQuality => &[AS_RAW_RMS_MAPPING_QUALITY_KEY],
            Self::RMSMappingQuality => &[RAW_MAPPING_QUALITY_WITH_DEPTH_KEY],
            Self::ASQualByDepth => &[AS_RAW_QUAL_APPROX_KEY, AS_QUAL_KEY, AS_VARIANT_DEPTH_KEY],
            Self::RawGtCount => &[RAW_GENOTYPE_COUNT_KEY],
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            Self::IndelClassify | Self::IndelLength => &[],
            Self::ASInbreedingCoeff
            | Self::ChromosomeCounts
            | Self::QualByDepth
            | Self::ExcessHet
            | Self::InbreedingCoeff
            | Self::BaseQualityRankSumTest
            | Self::MappingQualityRankSumTest
            | Self::ReadPosRankSumTest
            | Self::Coverage
            | Self::FisherStrand
            | Self::StrandOddsRatio => &[],
        }
    }
}

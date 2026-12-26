//! AlleleSpecificAnnotation marker and per-annotation empty raw values.
#![allow(non_snake_case)]
use crate::variant_annotator_engine_native::InfoFieldAnnotation;

impl InfoFieldAnnotation {
    pub(crate) fn isAlleleSpecific(self) -> bool {
        matches!(self,
            Self::ASBaseQualityRankSumTest | Self::ASFisherStrand | Self::ASInbreedingCoeff
            | Self::ASMappingQualityRankSumTest | Self::ASQualByDepth | Self::ASRMSMappingQuality
            | Self::ASReadPosRankSumTest | Self::ASStrandOddsRatio
        )
    }

    pub(crate) fn getEmptyRawValue(self) -> &'static str {
        match self {
            Self::ASFisherStrand | Self::ASStrandOddsRatio => "0,0",
            Self::ASBaseQualityRankSumTest | Self::ASMappingQualityRankSumTest
            | Self::ASReadPosRankSumTest => "",
            Self::ASRMSMappingQuality => "0.00",
            _ => "0",
        }
    }
}

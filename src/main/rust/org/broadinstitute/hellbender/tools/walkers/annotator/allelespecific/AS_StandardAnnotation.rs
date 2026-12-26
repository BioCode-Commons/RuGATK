//! Resolved membership of the AS_StandardAnnotation marker interface.
//! The GATK annotation descriptor orders these plugins by simple class name.
use crate::variant_annotator_engine_native::InfoFieldAnnotation::{self as Info, *};

pub(crate) const MEMBERS: &[(&str, Info)] = &[
    ("AS_BaseQualityRankSumTest", ASBaseQualityRankSumTest),
    ("AS_FisherStrand", ASFisherStrand),
    ("AS_InbreedingCoeff", ASInbreedingCoeff),
    ("AS_MappingQualityRankSumTest", ASMappingQualityRankSumTest),
    ("AS_QualByDepth", ASQualByDepth),
    ("AS_RMSMappingQuality", ASRMSMappingQuality),
    ("AS_ReadPosRankSumTest", ASReadPosRankSumTest),
    ("AS_StrandOddsRatio", ASStrandOddsRatio),
];

#![allow(non_camel_case_types, non_snake_case)]
use crate::parameter_enum::ParameterEnum;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum CopyRatioParameter {
    VARIANCE,
    OUTLIER_PROBABILITY,
    SEGMENT_MEANS,
    OUTLIER_INDICATORS,
}

impl CopyRatioParameter {
    pub fn name(self) -> &'static str {
        match self {
            Self::VARIANCE => "CR_variance",
            Self::OUTLIER_PROBABILITY => "CR_outlier_probability",
            Self::SEGMENT_MEANS => "CR_segment_means",
            Self::OUTLIER_INDICATORS => "CR_outlier_indicators",
        }
    }
}

impl ParameterEnum for CopyRatioParameter {
    const CLASS_NAME: &'static str =
        "org.broadinstitute.hellbender.tools.copynumber.models.CopyRatioParameter";

    fn values() -> &'static [Self] {
        &[
            Self::VARIANCE,
            Self::OUTLIER_PROBABILITY,
            Self::SEGMENT_MEANS,
            Self::OUTLIER_INDICATORS,
        ]
    }

    fn toString(self) -> &'static str {
        match self {
            Self::VARIANCE => "VARIANCE",
            Self::OUTLIER_PROBABILITY => "OUTLIER_PROBABILITY",
            Self::SEGMENT_MEANS => "SEGMENT_MEANS",
            Self::OUTLIER_INDICATORS => "OUTLIER_INDICATORS",
        }
    }
}

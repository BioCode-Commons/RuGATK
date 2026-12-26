#![allow(non_camel_case_types, non_snake_case)]
use crate::parameter_enum::ParameterEnum;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum AlleleFractionParameter {
    MEAN_BIAS,
    BIAS_VARIANCE,
    OUTLIER_PROBABILITY,
    MINOR_ALLELE_FRACTIONS,
}

impl AlleleFractionParameter {
    pub fn name(self) -> &'static str {
        match self {
            Self::MEAN_BIAS => "AF_reference_bias_mean",
            Self::BIAS_VARIANCE => "AF_reference_bias_variance",
            Self::OUTLIER_PROBABILITY => "AF_outlier_probability",
            Self::MINOR_ALLELE_FRACTIONS => "AF_minor_allele_fractions",
        }
    }
}

impl ParameterEnum for AlleleFractionParameter {
    const CLASS_NAME: &'static str =
        "org.broadinstitute.hellbender.tools.copynumber.models.AlleleFractionParameter";

    fn values() -> &'static [Self] {
        &[
            Self::MEAN_BIAS,
            Self::BIAS_VARIANCE,
            Self::OUTLIER_PROBABILITY,
            Self::MINOR_ALLELE_FRACTIONS,
        ]
    }

    fn toString(self) -> &'static str {
        match self {
            Self::MEAN_BIAS => "MEAN_BIAS",
            Self::BIAS_VARIANCE => "BIAS_VARIANCE",
            Self::OUTLIER_PROBABILITY => "OUTLIER_PROBABILITY",
            Self::MINOR_ALLELE_FRACTIONS => "MINOR_ALLELE_FRACTIONS",
        }
    }
}

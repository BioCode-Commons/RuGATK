//! GATK 4.7.0.0 ClippingRepresentation.
#![allow(non_camel_case_types)]
use crate::failure::{Failure, HtsResult};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum ClippingRepresentation {
    WRITE_NS,
    WRITE_Q0S,
    WRITE_NS_Q0S,
    SOFTCLIP_BASES,
    HARDCLIP_BASES,
    REVERT_SOFTCLIPPED_BASES,
}

impl ClippingRepresentation {
    pub(crate) fn parse(raw: &str) -> HtsResult<Self> {
        Ok(match raw {
            "WRITE_NS" => Self::WRITE_NS,
            "WRITE_Q0S" => Self::WRITE_Q0S,
            "WRITE_NS_Q0S" => Self::WRITE_NS_Q0S,
            "SOFTCLIP_BASES" => Self::SOFTCLIP_BASES,
            "HARDCLIP_BASES" => Self::HARDCLIP_BASES,
            "REVERT_SOFTCLIPPED_BASES" => Self::REVERT_SOFTCLIPPED_BASES,
            _ => return Err(Failure(1, format!(
                "Argument clip-representation has a bad value: {raw}. '{raw}' is not a valid value for ClippingRepresentation. Allowed values are Possible values: {{WRITE_NS, WRITE_Q0S, WRITE_NS_Q0S, SOFTCLIP_BASES, HARDCLIP_BASES, REVERT_SOFTCLIPPED_BASES}} "
            ))),
        })
    }

    pub(crate) fn presorted(self) -> bool {
        matches!(self, Self::WRITE_NS | Self::WRITE_Q0S | Self::WRITE_NS_Q0S)
    }
}

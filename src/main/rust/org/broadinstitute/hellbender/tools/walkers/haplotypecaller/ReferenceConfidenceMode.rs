//! Emission modes in GATK declaration order.
#![allow(non_camel_case_types)]

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReferenceConfidenceMode {
    NONE,
    BP_RESOLUTION,
    GVCF,
}

//! Emission modes in GATK declaration order.
#![allow(non_camel_case_types)]

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReferenceConfidenceMode {
    NONE,
    BP_RESOLUTION,
    GVCF,
    /// Explicit Java null. This is not a named command-line value. It compares
    /// unequal to both NONE (enable reference output) and GVCF (block output).
    #[doc(hidden)]
    Null,
}

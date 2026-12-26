//! The three independent classes of Mutect2 filtering errors.
#![allow(non_camel_case_types)]
#[derive(Debug, Copy, Clone, Eq, PartialEq, Hash)]
pub enum ErrorType {
    ARTIFACT,
    NON_SOMATIC,
    SEQUENCING,
}

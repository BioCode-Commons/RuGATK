//! Site-frequency and completion decisions from GetPileupSummaries in GATK 4.7.0.0.
#![allow(non_snake_case)]

/// The two CLI limits are exclusive. Both comparisons reject NaN.
pub fn alleleFrequencyInRange(minimum: f64, frequency: f64, maximum: f64) -> bool {
    minimum < frequency && frequency < maximum
}

/// An empty traversal succeeds. Missing AF is fatal only when no qualifying variant had AF.
pub fn onTraversalSuccess(saw_without_frequency: bool, saw_with_frequency: bool) -> bool {
    !saw_without_frequency || saw_with_frequency
}

pub const fn requiresReads() -> bool {
    true
}
pub const fn requiresReference() -> bool {
    false
}
pub const fn requiresIntervals() -> bool {
    true
}
pub const fn requiresFeatures() -> bool {
    true
}

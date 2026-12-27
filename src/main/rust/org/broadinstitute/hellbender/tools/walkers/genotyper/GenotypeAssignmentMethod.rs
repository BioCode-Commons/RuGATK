//! Genotype assignment methods in Java declaration order.
#![allow(non_camel_case_types)]
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum GenotypeAssignmentMethod {
    SET_TO_NO_CALL,
    USE_PLS_TO_ASSIGN,
    USE_POSTERIORS_ANNOTATION,
    SET_TO_NO_CALL_NO_ANNOTATIONS,
    BEST_MATCH_TO_ORIGINAL,
    DO_NOT_ASSIGN_GENOTYPES,
    USE_POSTERIOR_PROBABILITIES,
    PREFER_PLS,
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
impl GenotypeAssignmentMethod {
    /// Keep the declaration order used in Barclay's possible-values text.
    pub(crate) const VALUES: [(Self, &'static str); 8] = [
        (Self::SET_TO_NO_CALL, "SET_TO_NO_CALL"),
        (Self::USE_PLS_TO_ASSIGN, "USE_PLS_TO_ASSIGN"),
        (Self::USE_POSTERIORS_ANNOTATION, "USE_POSTERIORS_ANNOTATION"),
        (Self::SET_TO_NO_CALL_NO_ANNOTATIONS, "SET_TO_NO_CALL_NO_ANNOTATIONS"),
        (Self::BEST_MATCH_TO_ORIGINAL, "BEST_MATCH_TO_ORIGINAL"),
        (Self::DO_NOT_ASSIGN_GENOTYPES, "DO_NOT_ASSIGN_GENOTYPES"),
        (Self::USE_POSTERIOR_PROBABILITIES, "USE_POSTERIOR_PROBABILITIES"),
        (Self::PREFER_PLS, "PREFER_PLS"),
    ];

    #[allow(non_snake_case)]
    pub(crate) fn valueOf(name: &str) -> Option<Self> {
        Self::VALUES.iter().find_map(|&(item, label)| (label == name).then_some(item))
    }
}

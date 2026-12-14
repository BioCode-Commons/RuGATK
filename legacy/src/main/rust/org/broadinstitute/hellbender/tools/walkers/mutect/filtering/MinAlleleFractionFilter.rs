//! Per-allele minimum of the maximum observed tumor allele fraction.
#![allow(non_snake_case)]

/// The Genotype and filtering engine are virtual JVM objects. A missing AF
/// excludes the genotype without dispatching its isTumor test.
pub fn acceptsGenotype(hasAlleleFraction: bool, isTumor: bool) -> bool {
    hasAlleleFraction && isTumor
}

pub fn includesAllele(equalsReference: bool) -> bool {
    !equalsReference
}

/// The release uses the JDK's Stream.max(Double::compare), including its
/// ordering of NaN and signed zero, and supplies 1.0 for an empty Optional.
pub fn areAllelesArtifacts(maximumOrDefault: f64, minAf: f64) -> bool {
    maximumOrDefault < minAf
}

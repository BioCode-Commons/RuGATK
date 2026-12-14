//! GATK's immutable diploid genotype-count triple.
#![allow(non_snake_case)]
#[derive(Debug, Copy, Clone, Default)]
pub struct GenotypeCounts {
    reference: f64,
    heterozygous: f64,
    homozygous_variant: f64,
}

impl GenotypeCounts {
    pub fn new(reference: f64, heterozygous: f64, homozygous_variant: f64) -> Self {
        Self {
            reference,
            heterozygous,
            homozygous_variant,
        }
    }
    pub fn getRefs(self) -> f64 {
        self.reference
    }
    pub fn getHets(self) -> f64 {
        self.heterozygous
    }
    pub fn getHoms(self) -> f64 {
        self.homozygous_variant
    }
}

/// The Java API exposes these immutable Rust values through three final doubles.
pub const ABI_FIELDS: [(&str, &str); 3] =
    [("ref", "getRefs"), ("het", "getHets"), ("hom", "getHoms")];

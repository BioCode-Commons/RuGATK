//! Genotype counts and ranks in GATK 4.7.0.0 PL order.
use crate::genotype_math::{evaluate, evaluate_int};

/// Number of genotypes before the first one containing `allele`.
pub fn index_of_first_genotype_with_allele(ploidy: u32, allele: u32) -> Result<i64, String> {
    evaluate("first", [ploidy, allele])
}

pub fn genotype_count(ploidy: u32, allele_count: u32) -> Result<i32, String> {
    evaluate_int("count", [ploidy, allele_count])
}

/// The release accepts indices in any order and returns a signed Java int.
pub fn alleles_to_index(alleles: &[u32]) -> Result<i32, String> {
    evaluate_int("alleles", alleles.iter().copied())
}

pub fn allele_counts_to_index(counts: &[(u32, u32)]) -> Result<i32, String> {
    evaluate_int(
        "counts",
        counts.iter().flat_map(|&(allele, copies)| [allele, copies]),
    )
}

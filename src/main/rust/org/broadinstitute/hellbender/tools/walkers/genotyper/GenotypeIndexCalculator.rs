//! Genotype counts and ranks in GATK 4.7.0.0 PL order.
#![allow(non_snake_case)] // GATK symbols are kept for source-to-source comparison.
use crate::genotype_math::{approximate_binomial_diagnostic, binomial, java_int};

pub use alleleCountsToIndex as allele_counts_to_index;
pub use allelesToIndex as alleles_to_index;
pub use genotypeCount as genotype_count;
pub use indexOfFirstGenotypeWithAllele as index_of_first_genotype_with_allele;

fn binomial_args(ploidy: i32, allele: i32) -> (i32, i32) {
    (
        ploidy.wrapping_add(allele).wrapping_sub(1),
        allele.wrapping_sub(1),
    )
}

fn first_index(ploidy: i32, allele: i32) -> Result<i64, String> {
    if allele == 0 {
        return Ok(0);
    }
    let (n, k) = binomial_args(ploidy, allele);
    binomial(n, k)
}

/// Number of genotypes before the first one containing `allele`.
pub fn indexOfFirstGenotypeWithAllele(ploidy: u32, allele: u32) -> Result<i64, String> {
    first_index(java_int(ploidy)?, java_int(allele)?)
}

pub fn genotypeCount(ploidy: u32, allele_count: u32) -> Result<i32, String> {
    let (ploidy, allele_count) = (java_int(ploidy)?, java_int(allele_count)?);
    let result = first_index(ploidy, allele_count)?;
    if result == -1 || result >= i64::from(i32::MAX) {
        let (n, k) = binomial_args(ploidy, allele_count);
        let approx = approximate_binomial_diagnostic(n, k)?;
        return Err(format!("java.lang.IllegalArgumentException: the number of genotypes is too large for ploidy {ploidy} and {allele_count} alleles: approx. {approx}"));
    }
    Ok(result as i32)
}

// GATK narrows each long binomial term to a Java int before summing.
fn calculateIndex(
    mut ploidy: i32,
    descending: impl Iterator<Item = (i32, i32)>,
) -> Result<i32, String> {
    let mut index = 0_i32;
    for (allele, copies) in descending {
        if allele == 0 {
            ploidy -= copies;
        } else {
            for _ in 0..copies {
                index = index.wrapping_add(first_index(ploidy, allele)? as i32);
                ploidy -= 1;
            }
        }
    }
    Ok(index)
}

/// The release accepts indices in any order and returns a signed Java int.
pub fn allelesToIndex(alleles: &[u32]) -> Result<i32, String> {
    let ploidy =
        i32::try_from(alleles.len()).map_err(|_| "allele array exceeds the Java int range")?;
    let mut sorted = alleles
        .iter()
        .copied()
        .map(java_int)
        .collect::<Result<Vec<_>, _>>()?;
    sorted.sort_unstable();
    calculateIndex(ploidy, sorted.into_iter().rev().map(|allele| (allele, 1)))
}

/// The original unsigned-pair Rust API for Java's `alleleCountsToIndex(int...)`.
pub fn alleleCountsToIndex(counts: &[(u32, u32)]) -> Result<i32, String> {
    let mut flat = Vec::with_capacity(counts.len() * 2);
    for &(allele, copies) in counts {
        flat.extend([java_int(allele)?, java_int(copies)?]);
    }
    flat_counts::alleleCountsToIndex(&flat)
}

/// Java overload with descriptor `([I)I`.
pub mod flat_counts {
    pub fn alleleCountsToIndex(allele_count_array: &[i32]) -> Result<i32, String> {
        let (pairs, remainder) = allele_count_array.as_chunks::<2>();
        if !remainder.is_empty() {
            return Err("java.lang.IllegalArgumentException: the allele counts array cannot have odd length".into());
        }
        // Java allocates its expanded array before checking individual copy counts.
        let ploidy = pairs.iter().fold(0_i32, |p, pair| p.wrapping_add(pair[1]));
        if ploidy < 0 {
            return Err(format!("java.lang.NegativeArraySizeException: {ploidy}"));
        }
        let mut used = 0;
        let mut sorted = Vec::with_capacity(pairs.len());
        for &[allele, copies] in pairs {
            if copies < 0 {
                return Err(
                    "java.lang.IllegalArgumentException: no allele count can be less than 0".into(),
                );
            }
            if copies > ploidy - used {
                return Err(format!("java.lang.ArrayIndexOutOfBoundsException: Index {ploidy} out of bounds for length {ploidy}"));
            }
            used += copies;
            sorted.push((allele, copies));
        }
        sorted.sort_unstable_by_key(|&(allele, _)| allele);
        super::calculateIndex(ploidy, sorted.into_iter().rev())
    }
}

/// Java overload `alleleCountsToIndex(GenotypeAlleleCounts, int[])`.
pub mod remapped {
    use crate::genotype_allele_counts::GenotypeAlleleCounts;

    pub fn alleleCountsToIndex(
        new_gac: &GenotypeAlleleCounts,
        new_to_old_allele_map: &[i32],
    ) -> Result<i32, String> {
        let ploidy = super::java_int(new_gac.ploidy())?;
        let mut sorted = Vec::with_capacity(new_gac.distinct_allele_count());
        for &(new_allele, count) in new_gac.allele_counts() {
            let old = new_to_old_allele_map.get(new_allele as usize).ok_or_else(||
                format!("java.lang.ArrayIndexOutOfBoundsException: Index {new_allele} out of bounds for length {}",new_to_old_allele_map.len()))?;
            sorted.push((*old, super::java_int(count)?));
        }
        // Multiple new alleles may map to the same old allele.
        sorted.sort_unstable_by_key(|&(allele, _)| allele);
        super::calculateIndex(ploidy, sorted.into_iter().rev())
    }
}

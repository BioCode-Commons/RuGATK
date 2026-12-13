//! Genotype counts and ranks in GATK 4.7.0.0 PL order.
use crate::genotype_math::{approximate_binomial_diagnostic, binomial, java_int};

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
pub fn index_of_first_genotype_with_allele(ploidy: u32, allele: u32) -> Result<i64, String> {
    first_index(java_int(ploidy)?, java_int(allele)?)
}

pub fn genotype_count(ploidy: u32, allele_count: u32) -> Result<i32, String> {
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
fn calculate_index(mut ploidy: i32, descending: impl Iterator<Item = i32>) -> Result<i32, String> {
    let mut index = 0_i32;
    for allele in descending.take_while(|&allele| allele != 0) {
        index = index.wrapping_add(first_index(ploidy, allele)? as i32);
        ploidy -= 1;
    }
    Ok(index)
}

/// The release accepts indices in any order and returns a signed Java int.
pub fn alleles_to_index(alleles: &[u32]) -> Result<i32, String> {
    let ploidy =
        i32::try_from(alleles.len()).map_err(|_| "allele array exceeds the Java int range")?;
    let mut sorted = alleles
        .iter()
        .copied()
        .map(java_int)
        .collect::<Result<Vec<_>, _>>()?;
    sorted.sort_unstable();
    calculate_index(ploidy, sorted.into_iter().rev())
}

pub fn allele_counts_to_index(counts: &[(u32, u32)]) -> Result<i32, String> {
    let mut sorted = Vec::with_capacity(counts.len());
    let mut total = 0_i64;
    for &(allele, copies) in counts {
        let (allele, copies) = (java_int(allele)?, java_int(copies)?);
        total += i64::from(copies);
        sorted.push((allele, copies));
    }
    let ploidy = total as i32;
    if ploidy < 0 {
        return Err(format!("java.lang.NegativeArraySizeException: {ploidy}"));
    }
    if total != i64::from(ploidy) {
        // The Java array's wrapped length is too short for the expanded copies.
        return Err(format!("java.lang.ArrayIndexOutOfBoundsException: Index {ploidy} out of bounds for length {ploidy}"));
    }
    sorted.sort_unstable_by_key(|&(allele, _)| allele);
    let descending = sorted
        .into_iter()
        .rev()
        .flat_map(|(allele, copies)| std::iter::repeat_n(allele, copies as usize));
    calculate_index(ploidy, descending)
}

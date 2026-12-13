//! Genotype counts and ranks in the PL ordering from GATK 4.7.0.0.

/// Number of genotypes before the first one containing `allele`.
pub fn index_of_first_genotype_with_allele(ploidy: u32, allele: u32) -> Result<u64, &'static str> {
    if allele == 0 {
        return Ok(0);
    }
    let n = ploidy as u64 + allele as u64 - 1;
    let k = u64::from(ploidy.min(allele - 1));
    let mut result = 1u128;
    for i in 1..=k {
        result = result * u128::from(n - k + i) / u128::from(i);
        if result > i64::MAX as u128 {
            return Err("genotype count exceeds Java long range");
        }
    }
    Ok(result as u64)
}

pub fn genotype_count(ploidy: u32, allele_count: u32) -> Result<u32, &'static str> {
    let count = index_of_first_genotype_with_allele(ploidy, allele_count)?;
    if count >= i32::MAX as u64 {
        return Err("genotype count exceeds the GATK indexing limit");
    }
    Ok(count as u32)
}

/// Input allele indices can occur in any order, including phased GT order.
pub fn alleles_to_index(alleles: &[u32]) -> Result<u32, &'static str> {
    let mut sorted = alleles.to_vec();
    sorted.sort_unstable();
    let mut rank = 0u64;
    for (i, allele) in sorted.into_iter().enumerate() {
        let copies = u32::try_from(i + 1).map_err(|_| "ploidy overflow")?;
        rank += index_of_first_genotype_with_allele(copies, allele)?;
        if rank > i32::MAX as u64 {
            return Err("genotype index exceeds Java int range");
        }
    }
    Ok(rank as u32)
}

pub fn allele_counts_to_index(counts: &[(u32, u32)]) -> Result<u32, &'static str> {
    let ploidy = counts
        .iter()
        .try_fold(0u32, |sum, &(_, n)| sum.checked_add(n))
        .ok_or("ploidy overflow")?;
    let mut alleles = Vec::new();
    alleles
        .try_reserve_exact(ploidy as usize)
        .map_err(|_| "ploidy exceeds available memory")?;
    for &(allele, copies) in counts {
        alleles.extend(std::iter::repeat_n(allele, copies as usize));
    }
    alleles_to_index(&alleles)
}

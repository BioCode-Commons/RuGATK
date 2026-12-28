//! Genotype counts and ranks in GATK 4.7.0.0 PL order.
#![allow(non_snake_case)] // GATK symbols are kept for source-to-source comparison.
use crate::genotype_math::{approximate_binomial_diagnostic, binomial, java_int};

use crate::index_range::IndexRange;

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
    signed_genotype_count(java_int(ploidy)?, java_int(allele_count)?)
}

fn signed_genotype_count(ploidy: i32, allele_count: i32) -> Result<i32, String> {
    let result = first_index(ploidy, allele_count)?;
    if result == -1 || result >= i64::from(i32::MAX) {
        let (n, k) = binomial_args(ploidy, allele_count);
        let message = approximate_binomial_diagnostic(n, k, ploidy, allele_count)?;
        return Err(format!("java.lang.IllegalArgumentException: {message}"));
    }
    Ok(result as i32)
}

// GATK narrows each long binomial term to a Java int before summing.
fn calculateIndex(
    ploidy: i32,
    descending: impl Iterator<Item = (i32, i32)>,
) -> Result<i32, String> {
    calculate_index_with(ploidy, descending, &mut first_index)
}

fn calculate_index_with(
    mut ploidy: i32,
    descending: impl Iterator<Item = (i32, i32)>,
    first_index: &mut impl FnMut(i32, i32) -> Result<i64, String>,
) -> Result<i32, String> {
    let mut index = 0_i32;
    for (allele, copies) in descending {
        if allele == 0 {
            ploidy -= copies;
        } else {
            let term = IndexRange::new(0, copies)?.sumInt(Some(&mut |_| {
                let value = first_index(ploidy, allele)? as i32;
                ploidy -= 1;
                Ok(value)
            }))?;
            index = index.wrapping_add(term);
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
        index_with(new_gac, new_to_old_allele_map, &mut super::first_index)
    }

    pub(super) fn index_with(
        new_gac: &GenotypeAlleleCounts,
        new_to_old_allele_map: &[i32],
        first_index: &mut impl FnMut(i32, i32) -> Result<i64, String>,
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
        super::calculate_index_with(ploidy, sorted.into_iter().rev(), first_index)
    }
}

/// GATK computeMaxAcceptableAlleleCount(int ploidy, int maxGenotypeCount).
pub fn computeMaxAcceptableAlleleCount(
    ploidy: i32,
    max_genotype_count: i32,
) -> Result<i32, String> {
    if ploidy < 0 {
        return Err(format!(
            "java.lang.IllegalArgumentException: negative ploidy {ploidy}"
        ));
    }
    if ploidy == 1 {
        return Ok(max_genotype_count);
    }
    #[cfg(feature = "jvm-free")]
    return native_max_alleles(ploidy, max_genotype_count);

    #[cfg(not(feature = "jvm-free"))]
    {
        use crate::genotype_math::{binomial_log, factorial_log, unary_double};
        // The HC worker already links the same JDK and Commons Math ports
        // as the JVM-free path on x86-64. Keep the Java exception path for
        // invalid inputs and any count the native implementation rejects.
        #[cfg(all(feature = "native-genotypes", target_arch = "x86_64"))]
        if ploidy > 1 && max_genotype_count > 0 {
            if let Ok(count) = native_max_alleles(ploidy, max_genotype_count) {
                return Ok(count);
            }
        }
        let log_limit = unary_double("log", f64::from(max_genotype_count))?;
        let x = unary_double(
            "exp",
            (factorial_log(ploidy as u32)? + log_limit) / f64::from(ploidy),
        )?;
        search_max_alleles(
            ploidy,
            log_limit,
            unary_double("floor", x)? as i32,
            unary_double("ceil", x)? as i32,
            binomial_log,
        )
    }
}

#[cfg(any(feature = "jvm-free", all(feature = "native-genotypes", target_arch = "x86_64")))]
fn native_max_alleles(ploidy: i32, max_genotype_count: i32) -> Result<i32, String> {
    // A nonpositive budget starts at allele count zero. As the search
    // descends, Commons Math first rejects n = -1 (not a negative k).
    // Zero ploidy with log(1) / 0 reaches the same check via NaN.
    if max_genotype_count <= 0 || (ploidy == 0 && max_genotype_count == 1) {
        return Err("org.apache.commons.math3.exception.NotPositiveException: must have n >= 0 for binomial coefficient (n, k), got n = -1".into());
    }
    let value = f64::from(max_genotype_count);
    #[cfg(target_arch = "x86_64")]
    let log_limit = rupicard_jdk::java::lang::math::log_with_reciprocal(
        value,
        crate::math_utils_native::reciprocalEstimate,
    );
    #[cfg(not(target_arch = "x86_64"))]
    let log_limit = value.ln();
    let x = commons_math::special::fast_exp_35(
        (commons_math::combinatorics::factorial_log(ploidy as u32) + log_limit)
            / f64::from(ploidy),
    );
    // Rust's saturating float-to-int cast matches Java d2i, including NaN.
    search_max_alleles(ploidy, log_limit, x.floor() as i32, x.ceil() as i32, |n, k| {
        commons_math::combinatorics::binomial_coefficient_log(n, k)
            .map_err(|e| format!("binomialCoefficientLog({n}, {k}): {e:?}"))
    })
}

fn search_max_alleles(
    ploidy: i32,
    log_limit: f64,
    lower: i32,
    mut a: i32,
    binomial_log: impl Fn(i32, i32) -> Result<f64, String>,
) -> Result<i32, String> {
    let lower = lower.wrapping_sub(ploidy).wrapping_sub(1);
    while a >= lower {
        let (n, k) = binomial_args(ploidy, a);
        if log_limit >= binomial_log(n, k)? {
            return Ok(a);
        }
        a = a.wrapping_sub(1);
    }
    Err("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: This method must have implemented its search wrong.".into())
}

/// GATK newToOldGenotypeMap(int ploidy, int[] newToOldAlleleMap).
pub fn newToOldGenotypeMap(
    ploidy: i32,
    new_to_old_allele_map: Option<&[i32]>,
) -> Result<Vec<i32>, String> {
    let map = new_to_old_allele_map
        .ok_or("java.lang.IllegalArgumentException: Null object is not allowed here.")?;
    let allele_count =
        i32::try_from(map.len()).map_err(|_| "allele map exceeds the Java int range")?;
    let count = signed_genotype_count(ploidy, allele_count)?;
    map_with(ploidy, map, count, &mut first_index)
}

fn map_with(
    ploidy: i32,
    map: &[i32],
    count: i32,
    first_index: &mut impl FnMut(i32, i32) -> Result<i64, String>,
) -> Result<Vec<i32>, String> {
    use crate::genotype_allele_counts::GenotypeAlleleCounts;
    if count < 0 {
        return Err(format!("java.lang.NegativeArraySizeException: {count}"));
    }
    let mut result = vec![0; count as usize];
    // The Java iterator constructs first(ploidy) even when count is zero.
    if ploidy < 0 {
        return Err("java.lang.IllegalArgumentException: the ploidy must be 0 or greater".into());
    }
    let mut genotype = GenotypeAlleleCounts::first(ploidy as u32);
    for (index, value) in result.iter_mut().enumerate() {
        if index != 0 {
            genotype.increase();
        }
        *value = remapped::index_with(&genotype, map, first_index)?;
    }
    Ok(result)
}

/// PL reindexing on the native GenomicsDB path. This reuses the exact
/// integer coefficients from the same RuPicard revision as the JDK port.
#[cfg(feature = "native-genotypes")]
pub mod native {
    pub fn indexOfFirstGenotypeWithAllele(ploidy: i32, allele: i32) -> Result<i64, String> {
        if allele == 0 {
            return Ok(0);
        }
        let (n, k) = super::binomial_args(ploidy, allele);
        commons_math::combinatorics::binomial_coefficient(n, k)
            .map_err(|e| {
        // Commons Math checks k > n before n < 0. MessageFormat groups
        // integral arguments using the CLI's US locale, even after overflow.
        fn integer(v: i32) -> String {
            let mut s = v.to_string();
            let mut i = s.len();
            while i > 3 + usize::from(v < 0) {
                i -= 3;
                s.insert(i, ',');
            }
            s
        }
                if n<k {
                    format!("org.apache.commons.math3.exception.NumberIsTooLargeException: must have n >= k for binomial coefficient (n, k), got k = {}, n = {}",integer(k),integer(n))
                } else {
                    format!("binomialCoefficient({n}, {k}): {e:?}")
                }
            })
    }

    pub fn genotypeCount(ploidy: i32, alleles: i32) -> Result<i32, String> {
        let count = indexOfFirstGenotypeWithAllele(ploidy, alleles)?;
        if count >= i64::from(i32::MAX) {
            return Err(format!("java.lang.IllegalArgumentException: the number of genotypes is too large for ploidy {ploidy} and {alleles} alleles: approx. {count}"));
        }
        Ok(count as i32)
    }

    /// The caller has grouped allele counts in increasing allele order.
    #[cfg(feature = "jvm-free")]
    pub(crate) fn alleleCountsToIndex(
        ploidy: i32,
        ascending: impl DoubleEndedIterator<Item = (i32, i32)>,
    ) -> Result<i32, String> {
        super::calculate_index_with(ploidy, ascending.rev(), &mut indexOfFirstGenotypeWithAllele)
    }

    pub fn newToOldGenotypeMap(ploidy: i32, map: &[i32]) -> Result<Vec<i32>, String> {
        let alleles =
            i32::try_from(map.len()).map_err(|_| "allele map exceeds the Java int range")?;
        let count = genotypeCount(ploidy, alleles)?;
        super::map_with(ploidy, map, count, &mut indexOfFirstGenotypeWithAllele)
    }
}

/// JNI callers already own an HTSJDK JVM. Use its Commons Math classes and
/// leave exceptions pending on the original thread instead of starting a worker.
#[cfg(feature = "htsjdk-jni")]
pub(crate) mod in_process {
    use crate::commons_binomial;
    use jni::JNIEnv;

    pub(crate) fn indexOfFirstGenotypeWithAllele(
        env: &mut JNIEnv,
        ploidy: i32,
        allele: i32,
    ) -> Result<i64, String> {
        if allele == 0 {
            return Ok(0);
        }
        let (n, k) = super::binomial_args(ploidy, allele);
        // Keep the original Java exception type and diagnostics on failure.
        if let Ok(exact) = commons_math::combinatorics::binomial_coefficient(n, k) {
            return Ok(exact);
        }
        commons_binomial::coefficient(env, n, k).map_err(|e| e.to_string())
    }

    pub(crate) fn genotypeCount(
        env: &mut JNIEnv,
        ploidy: i32,
        alleles: i32,
    ) -> Result<i32, String> {
        let count = indexOfFirstGenotypeWithAllele(env, ploidy, alleles)?;
        if count == -1 || count >= i64::from(i32::MAX) {
            let (n, k) = super::binomial_args(ploidy, alleles);
            let diagnostic = commons_binomial::diagnostic(env, n, k, ploidy, alleles)
                .map_err(|e| e.to_string())?;
            return Err(format!("java.lang.IllegalArgumentException: {diagnostic}"));
        }
        Ok(count as i32)
    }

    /// Counts are in ascending allele order and include zero-count entries.
    pub(crate) fn alleleCountsToIndex(
        env: &mut JNIEnv,
        ploidy: i32,
        counts: impl DoubleEndedIterator<Item = (i32, i32)>,
    ) -> Result<i32, String> {
        super::calculate_index_with(ploidy, counts.rev(), &mut |p, a| {
            indexOfFirstGenotypeWithAllele(env, p, a)
        })
    }

    pub(crate) fn newToOldGenotypeMap(
        env: &mut JNIEnv,
        ploidy: i32,
        map: &[i32],
    ) -> Result<Vec<i32>, String> {
        let alleles =
            i32::try_from(map.len()).map_err(|_| "allele map exceeds the Java int range")?;
        let count = genotypeCount(env, ploidy, alleles)?;
        super::map_with(ploidy, map, count, &mut |p, a| {
            indexOfFirstGenotypeWithAllele(env, p, a)
        })
    }
}

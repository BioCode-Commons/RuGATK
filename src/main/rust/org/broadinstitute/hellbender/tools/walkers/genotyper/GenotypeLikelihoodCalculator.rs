//! GATK 4.7.0.0 genotype likelihoods in canonical unphased genotype order.
use crate::{genotype_allele_counts::GenotypeAlleleCounts, likelihood_matrix::LikelihoodMatrix};

pub fn log10GenotypeLikelihoods(
    ploidy: i32,
    log10AlleleLikelihoods: LikelihoodMatrix<'_>,
) -> Result<ruhtsjdk::htsjdk::variant::variantcontext::GenotypeLikelihoods, String> {
    computeLog10GenotypeLikelihoods(ploidy, log10AlleleLikelihoods)
        .map(ruhtsjdk::htsjdk::variant::variantcontext::GenotypeLikelihoods::fromLog10Likelihoods)
}

pub fn computeLog10GenotypeLikelihoods(
    ploidy: i32,
    log10AlleleLikelihoods: LikelihoodMatrix<'_>,
) -> Result<Vec<f64>, String> {
    let allele_count = log10AlleleLikelihoods.numberOfAlleles();
    let scaled =
        (allele_count > 2 && ploidy > 2).then(|| rescaledNonLogLikelihoods(log10AlleleLikelihoods));
    let count = crate::genotype_index_calculator::native::genotypeCount(ploidy, allele_count)?;
    if allele_count == 2 && (1..=32).contains(&ploidy) && count == ploidy + 1 {
        return Ok(biallelicLikelihoods(
            ploidy as usize,
            log10AlleleLikelihoods,
        ));
    }

    calculateRows(
        ploidy as u32,
        log10AlleleLikelihoods,
        scaled,
        count,
        crate::qual_quantizer::log10,
        crate::math_utils_native::approximateLog10SumLog10,
    )
}

fn rescaledNonLogLikelihoods(likelihoods: LikelihoodMatrix<'_>) -> (Vec<Vec<f64>>, f64) {
    use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
    use rupicard_jdk::java::lang::math::max_f64;
    let rows = likelihoods.rows();
    let mut maxima = vec![f64::NEG_INFINITY; likelihoods.evidenceCount() as usize];
    for &row in rows {
        for (max, &value) in maxima.iter_mut().zip(row) {
            *max = max_f64(*max, value);
        }
    }
    let scale = maxima.iter().fold(0.0, |sum, v| sum + v);
    let linear = rows
        .iter()
        .map(|row| {
            row.iter()
                .zip(&maxima)
                .map(|(value, max)| probability_pow10(value - max))
                .collect()
        })
        .collect();
    (linear, scale)
}

/// The same canonical PL iteration and floating-point reduction for both
/// math implementations. Read-only rows never require a matrix copy.
fn calculateRows(
    ploidy: u32,
    matrix: LikelihoodMatrix<'_>,
    scaled: Option<(Vec<Vec<f64>>, f64)>,
    count: i32,
    log10: impl Fn(f64) -> f64,
    approximateLog10SumLog10: impl Fn(f64, f64) -> f64,
) -> Result<Vec<f64>, String> {
    let read_count = matrix.evidenceCount() as usize;
    let rows = matrix.rows();
    let mut per_read = if scaled.is_some() {
        vec![0.0; read_count]
    } else {
        Vec::new()
    };
    let mut result = Vec::with_capacity(count as usize);
    let mut genotype = GenotypeAlleleCounts::first(ploidy);
    for index in 0..count {
        if index > 0 {
            genotype.increase();
        }
        let log10_likelihood = match genotype.allele_counts() {
            [(allele, _)] => rows[*allele as usize].iter().fold(0.0, |sum, v| sum + v),
            [(a1, count1), (a2, _)] => {
                let log_count1 = log10(f64::from(*count1));
                let log_count2 = log10(f64::from(ploidy - count1));
                let mut sum = 0.0;
                for (&first, &second) in rows[*a1 as usize].iter().zip(rows[*a2 as usize]) {
                    sum += approximateLog10SumLog10(first + log_count1, second + log_count2);
                }
                sum - (read_count as f64) * log10(f64::from(ploidy))
            }
            alleles => {
                // In the source the empty genotype dereferences the null work buffer.
                const NULL_BUFFER: &str = r#"java.lang.NullPointerException: Cannot read the array length because "a" is null"#;
                let (linear, scale) = scaled.as_ref().ok_or(NULL_BUFFER)?;
                per_read.fill(0.0);
                for &(allele, copies) in alleles {
                    for (sum, &likelihood) in per_read.iter_mut().zip(&linear[allele as usize]) {
                        *sum += f64::from(copies) * likelihood;
                    }
                }
                let sum = per_read.iter().fold(0.0, |sum, &v| sum + log10(v));
                sum - (read_count as f64) * log10(f64::from(ploidy)) + scale
            }
        };
        result.push(log10_likelihood);
    }
    Ok(result)
}

/// In canonical order for two alleles the count of allele 1 runs from 0
/// through ploidy, and the count of allele 0 is always its complement.
/// This is the same order as GenotypeAlleleCounts.increase, without an
/// allocated count vector and a second allocation for the first mixture.
fn biallelicLikelihoods(ploidy: usize, matrix: LikelihoodMatrix<'_>) -> Vec<f64> {
    use crate::{math_utils_native::approximateLog10SumLog10, qual_quantizer::log10};
    use std::sync::OnceLock;
    // Cache only positive integer copy counts actually observed. The
    // per-read likelihoods and floating-point arguments are never keyed.
    static LOGS: [OnceLock<f64>; 32] = [const { OnceLock::new() }; 32];
    fn logCopies(copies: usize) -> f64 {
        *LOGS[copies - 1].get_or_init(|| log10(copies as f64))
    }
    let rows = matrix.rows();
    let (first, second) = (rows[0], rows[1]);
    let mut result = Vec::with_capacity(ploidy + 1);
    result.push(first.iter().fold(0.0, |sum, &v| sum + v));
    if ploidy > 1 {
        let denominator = f64::from(matrix.evidenceCount()) * logCopies(ploidy);
        for second_count in 1..ploidy {
            let x = logCopies(ploidy - second_count);
            let y = logCopies(second_count);
            let mut sum = 0.0;
            for (&a, &b) in first.iter().zip(second) {
                sum += approximateLog10SumLog10(a + x, b + y);
            }
            result.push(sum - denominator);
        }
    }
    result.push(second.iter().fold(0.0, |sum, &v| sum + v));
    result
}

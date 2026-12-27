//! Genotype likelihood adjustments in the two original per-strand reduction orders.
#![allow(non_snake_case, clippy::too_many_arguments)]
use crate::{
    allele_list::{invalid, AlleleRef},
    dragen_genotypes_model::DragenReadContainer,
    failure::{Failure, HtsResult},
    frdbqd_utils::{self, Direction},
    genotype_index_calculator::native as index,
    likelihood_matrix::LikelihoodMatrix,
    math_utils_native::approximateLog10SumLog10,
    qual_quantizer::log10,
};
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
use rupicard_jdk::java::lang::math::{max_f64, min_f64};

const BQD_FIXED_ERROR_RATE: f64 = 0.5;
const PHRED_SCALED_ADJUSTMENT_FOR_BQ_SCORE: f64 = 2.5;

fn bounds(index: i32, len: usize) -> Failure {
    Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {len}"))
}

fn evidence_index(read: &DragenReadContainer, matrix: LikelihoodMatrix<'_>) -> HtsResult<usize> {
    let i = read.getIndexInLikelihoodsObject();
    if i < 0 || i >= matrix.evidenceCount() {
        return Err(bounds(i, matrix.evidenceCount() as usize));
    }
    Ok(i as usize)
}

fn emptyArray(ploidy: i32, matrix: LikelihoodMatrix, alleles: &[AlleleRef]) -> HtsResult<Vec<f64>> {
    if alleles.len() != matrix.numberOfAlleles() as usize || alleles.is_empty() {
        return Err(invalid("alleleIndex"));
    }
    let count =
        index::genotypeCount(ploidy, matrix.numberOfAlleles()).map_err(|e| Failure(3, e))?;
    Ok(vec![
        f64::NEG_INFINITY;
        usize::try_from(count).map_err(|_| Failure(
            3,
            format!("java.lang.NegativeArraySizeException: {count}")
        ))?
    ])
}
fn homozygous(ploidy: i32, a: usize) -> HtsResult<usize> {
    Ok(
        index::alleleCountsToIndex(ploidy, std::iter::once((a as i32, ploidy)))
            .map_err(|e| Failure(3, e))? as usize,
    )
}

fn homopolymerAdjustment(
    direction: Direction,
    reference: &[u8],
    offset: i32,
    base: i8,
) -> HtsResult<f64> {
    let range = direction
        .reference_window(offset, Some(reference.len() as i32))
        .ok_or_else(|| Failure(3, "java.lang.ArrayIndexOutOfBoundsException".into()))?;
    let slice = &reference[range.start as usize..range.end as usize];
    let mut bases = [0i8; 4];
    for (dst, &b) in bases.iter_mut().zip(slice) {
        *dst = b as i8;
    }
    let window = &bases[..slice.len()];
    Ok(match direction {
        Direction::Forward => frdbqd_utils::computeForwardHomopolymerAdjustment(window, base),
        Direction::Reverse => frdbqd_utils::computeReverseHomopolymerAdjustment(window, base),
    })
}

pub fn calculateBQDLikelihoods(
    ploidy: i32,
    sampleLikelihoods: LikelihoodMatrix,
    alleles: &[AlleleRef],
    strandForward: &[DragenReadContainer],
    strandReverse: &[DragenReadContainer],
    paddedReference: &[u8],
    offsetForRefIntoEvent: i32,
) -> HtsResult<Vec<f64>> {
    let rates = [
        log10(BQD_FIXED_ERROR_RATE),
        log10(1.0 - BQD_FIXED_ERROR_RATE),
    ];
    let mut output = emptyArray(ploidy, sampleLikelihoods, alleles)?;
    let reference = &alleles[0];
    for (gt, first) in alleles.iter().enumerate() {
        let indexForGT = homozygous(ploidy, gt)?;
        if indexForGT >= output.len() {
            return Err(bounds(indexForGT as i32, output.len()));
        }
        for (error, second) in alleles.iter().enumerate() {
            // Indexed allele lists reuse exactly one object per allele.
            if gt == error
                || first.length() != reference.length()
                || second.length() != reference.length()
            {
                continue;
            }
            let base = *second.getBases().first().ok_or_else(|| bounds(0, 0))? as i8;
            let f = homopolymerAdjustment(
                Direction::Forward,
                paddedReference,
                offsetForRefIntoEvent,
                base,
            )?;
            let r = homopolymerAdjustment(
                Direction::Reverse,
                paddedReference,
                offsetForRefIntoEvent,
                base,
            )?;
            let forwards = computeBQDModelForStrandData(
                sampleLikelihoods,
                strandForward,
                f,
                gt,
                error,
                rates,
            )?;
            let reverse = computeBQDModelForStrandData(
                sampleLikelihoods,
                strandReverse,
                r,
                gt,
                error,
                rates,
            )?;
            let score = (forwards + reverse) * -0.1;
            output[indexForGT] = max_f64(output[indexForGT], score);
        }
    }
    Ok(output)
}

fn computeBQDModelForStrandData(
    matrix: LikelihoodMatrix,
    reads: &[DragenReadContainer],
    homopolymerAdjustment: f64,
    gt: usize,
    error: usize,
    rates: [f64; 2],
) -> HtsResult<f64> {
    if reads.is_empty() {
        return Ok(0.0);
    }
    let n = reads.len();
    let mut cumulativeProbReadForErrorAllele = vec![0.0; n + 1];
    let mut cumulativeProbGenotype = vec![0.0; n + 1];
    let mut adjusted = vec![0.0; n + 1];
    let mut totalBaseQuality = 0.0;
    let mut denominator = 0;
    for (item, i) in reads.iter().zip(1usize..) {
        let (g, e) = if item.wasFilteredByHMM() {
            (0.0, 0.0)
        } else {
            let j = evidence_index(item, matrix)?;
            (matrix.rows()[gt][j], matrix.rows()[error][j])
        };
        let contribution = if g == 0.0 && e == 0.0 {
            0.0
        } else {
            -10.0 * approximateLog10SumLog10(e + rates[0], g + rates[1])
        };
        cumulativeProbReadForErrorAllele[i] =
            cumulativeProbReadForErrorAllele[i - 1] + contribution;
        cumulativeProbGenotype[i] = cumulativeProbGenotype[i - 1] + -10.0 * g;
        if let Some(quality) = item.checkedBaseQuality()? {
            totalBaseQuality += f64::from(quality);
            denominator += 1;
        }
        let count = if denominator == 0 { 1 } else { denominator };
        adjusted[i] = max_f64(
            0.0,
            (totalBaseQuality / f64::from(count)) * PHRED_SCALED_ADJUSTMENT_FOR_BQ_SCORE
                - homopolymerAdjustment,
        );
    }
    let mut minScoreFound = f64::INFINITY;
    for i in 0..=n {
        let score = adjusted[i]
            + cumulativeProbReadForErrorAllele[i]
            + (cumulativeProbGenotype[n] - cumulativeProbGenotype[i]);
        if minScoreFound > score {
            minScoreFound = score;
        }
    }
    Ok(minScoreFound)
}

pub fn calculateFRDLikelihoods(
    ploidy: i32,
    matrix: LikelihoodMatrix,
    alleles: &[AlleleRef],
    baseline: &[f64],
    reads: &mut [DragenReadContainer],
    snipAprioriHet: f64,
    indelAprioriHet: f64,
    maxEffectiveDepthForHetAdjustment: i32,
) -> HtsResult<Vec<f64>> {
    let mut output = emptyArray(ploidy, matrix, alleles)?;
    let reference = &alleles[0];
    for (foreign, allele) in alleles.iter().enumerate() {
        // Deliberately include symbolic alleles, as in 4.7.0.0.
        let isIndel = allele.length() != reference.length();
        let adjustment = if foreign == 0 {
            0.0
        } else {
            (if isIndel {
                indelAprioriHet
            } else {
                snipAprioriHet
            }) * -0.1
        };
        let thresholds = computeCriticalValues(reads, adjustment)?;
        for gt in 0..alleles.len() {
            if gt == foreign {
                continue;
            }
            let indexForGT = homozygous(ploidy, gt)?;
            if indexForGT >= output.len() {
                return Err(bounds(indexForGT as i32, output.len()));
            }
            let mut best = computeFRDModelForStrandData(
                matrix,
                gt,
                foreign,
                reads,
                Some(false),
                &thresholds.criticalThresholdsTotal,
            )?;
            for strand in [Some(true), None] {
                let next = computeFRDModelForStrandData(
                    matrix,
                    gt,
                    foreign,
                    reads,
                    strand,
                    &thresholds.criticalThresholdsTotal,
                )?;
                if best[0] < next[0] {
                    best = next;
                }
            }
            let adjusted = if maxEffectiveDepthForHetAdjustment > 0 {
                let score = best[0] - best[1];
                // allelesToIndex(gt,foreign) indexes a diploid mixture even for other ploidies.
                let (x, y) = if gt < foreign {
                    (gt, foreign)
                } else {
                    (foreign, gt)
                };
                let closest =
                    index::alleleCountsToIndex(2, [(x as i32, 1), (y as i32, 1)].into_iter())
                        .map_err(|e| Failure(3, e))? as usize;
                let mixture = *baseline
                    .get(closest)
                    .ok_or_else(|| bounds(closest as i32, baseline.len()))?
                    - -log10(0.5);
                let depth = matrix.evidenceCount();
                let cap = depth.min(maxEffectiveDepthForHetAdjustment);
                let value =
                    mixture + (score - mixture) * ((f64::from(cap) * 1.0) / f64::from(depth));
                value + best[1]
            } else {
                best[0]
            };
            output[indexForGT] = max_f64(output[indexForGT], adjusted);
        }
    }
    Ok(output)
}

fn computeFRDModelForStrandData(
    matrix: LikelihoodMatrix,
    gt: usize,
    foreign: usize,
    reads: &[DragenReadContainer],
    reverse: Option<bool>,
    criticalThresholdsSorted: &[f64],
) -> HtsResult<[f64; 2]> {
    let mut best = [f64::NEG_INFINITY, 0.0];
    if reads.is_empty() {
        return Ok(best);
    }
    let predicate = |c: &DragenReadContainer| reverse.is_none_or(|r| c.isReverseStrand() == r);
    for &logProbFAllele in criticalThresholdsSorted {
        let cutoff = |c: &DragenReadContainer, i: usize| {
            if c.getPhredPFValue() + 0.0000001 <= logProbFAllele {
                f64::NEG_INFINITY
            } else {
                matrix.rows()[foreign][i]
            }
        };
        let mut fAlleleProbRatio = 0.0;
        let mut fAlleleProbDenom = 0.0;
        for c in reads {
            if c.wasFilteredByHMM() || !predicate(c) {
                continue;
            }
            let i = evidence_index(c, matrix)?;
            let f = cutoff(c, i);
            let g = matrix.rows()[gt][i];
            fAlleleProbRatio += probability_pow10(f - approximateLog10SumLog10(f, g));
            fAlleleProbDenom += 1.0;
        }
        // An empty selected strand intentionally gives Math.min(NaN, 0.5).
        let beta = min_f64(fAlleleProbRatio / fAlleleProbDenom, 0.5);
        let logBeta = log10(beta);
        let logOther = log10(1.0 - beta);
        let mut cumulative = 0.0;
        for c in reads {
            if c.wasFilteredByHMM() {
                continue;
            }
            let i = evidence_index(c, matrix)?;
            let g = matrix.rows()[gt][i];
            cumulative += if predicate(c) {
                approximateLog10SumLog10(logBeta + cutoff(c, i), logOther + g)
            } else {
                g
            };
        }
        let local = max_f64(f64::NEG_INFINITY, logProbFAllele + cumulative);
        if local > best[0] {
            best = [max_f64(best[0], local), logProbFAllele];
        }
    }
    Ok(best)
}

// The two strand-specific sets are empty and unused in the pinned source.
// All three passes use the same Double.compareTo order over the union.
struct FRDCriticalThresholds {
    criticalThresholdsTotal: Vec<f64>,
}

fn computeCriticalValues(
    reads: &mut [DragenReadContainer],
    adjustment: f64,
) -> HtsResult<FRDCriticalThresholds> {
    let mut criticalThresholdsTotal = Vec::with_capacity(reads.len());
    for read in reads {
        let value = read.getPhredScaledMappingQuality()? * -0.1 + adjustment;
        read.setPhredPFValue(value);
        criticalThresholdsTotal.push(value);
    }
    // HashSet<Double>.add keeps the first NaN, and distinguishes signed
    // zeros. Arrays.sort orders all NaNs after positive infinity.
    let key = |v: f64| if v.is_nan() { f64::NAN } else { v };
    criticalThresholdsTotal.sort_by(|a, b| key(*a).total_cmp(&key(*b)));
    criticalThresholdsTotal.dedup_by(|a, b| key(*a).to_bits() == key(*b).to_bits());
    Ok(FRDCriticalThresholds {
        criticalThresholdsTotal,
    })
}

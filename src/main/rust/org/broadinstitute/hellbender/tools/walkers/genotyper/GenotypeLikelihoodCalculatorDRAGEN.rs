//! Base-quality-dropout and foreign-read-detection likelihoods in genotype-index order.
#![allow(non_snake_case, clippy::too_many_arguments)]
use crate::{
    allele_list::invalid,
    dragen_genotypes_model::DragenReadContainer,
    frdbqd_utils::{self, Direction},
    genotype_index_calculator::in_process as index,
    likelihood_matrix::LikelihoodMatrix,
    pairhmm::Log10Math,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JByteArray, JObjectArray},
    JNIEnv,
};

const BQD_FIXED_ERROR_RATE: f64 = 0.5;
const PHRED_SCALED_ADJUSTMENT_FOR_BQ_SCORE: f64 = 2.5;

pub(crate) fn maximum(env: &mut JNIEnv, a: f64, b: f64) -> HtsResult<f64> {
    Ok(env
        .call_static_method("java/lang/Math", "max", "(DD)D", &[a.into(), b.into()])?
        .d()?)
}
fn length(env: &mut JNIEnv, allele: &GlobalRef) -> HtsResult<i32> {
    Ok(env
        .call_method(allele.as_obj(), "length", "()I", &[])?
        .i()?)
}
fn emptyArray(
    env: &mut JNIEnv,
    ploidy: i32,
    matrix: LikelihoodMatrix,
    alleles: &[GlobalRef],
) -> HtsResult<Vec<f64>> {
    if alleles.len() != matrix.numberOfAlleles() as usize || alleles.is_empty() {
        return Err(invalid("alleleIndex"));
    }
    let count =
        index::genotypeCount(env, ploidy, matrix.numberOfAlleles()).map_err(|e| Failure(3, e))?;
    Ok(vec![f64::NEG_INFINITY; count as usize])
}
fn homozygous(env: &mut JNIEnv, ploidy: i32, a: usize) -> HtsResult<usize> {
    Ok(
        index::alleleCountsToIndex(env, ploidy, std::iter::once((a as i32, ploidy)))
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
    env: &mut JNIEnv,
    math: &Log10Math,
    ploidy: i32,
    sampleLikelihoods: LikelihoodMatrix,
    alleles: &[GlobalRef],
    strandForward: &[DragenReadContainer],
    strandReverse: &[DragenReadContainer],
    paddedReference: &[u8],
    offsetForRefIntoEvent: i32,
) -> HtsResult<Vec<f64>> {
    let rates = [
        math.ops.log10(BQD_FIXED_ERROR_RATE),
        math.ops.log10(1.0 - BQD_FIXED_ERROR_RATE),
    ];
    let mut output = emptyArray(env, ploidy, sampleLikelihoods, alleles)?;
    let reference = &alleles[0];
    for (gt, first) in alleles.iter().enumerate() {
        let indexForGT = homozygous(env, ploidy, gt)?;
        for (error, second) in alleles.iter().enumerate() {
            if env.is_same_object(first.as_obj(), second.as_obj())?
                || length(env, first)? != length(env, reference)?
                || length(env, second)? != length(env, reference)?
            {
                continue;
            }
            let b = env
                .call_method(second.as_obj(), "getBases", "()[B", &[])?
                .l()?;
            let bases = env.auto_local(JByteArray::from(b));
            let mut base = [0i8];
            env.get_byte_array_region(&*bases, 0, &mut base)?;
            let f = homopolymerAdjustment(
                Direction::Forward,
                paddedReference,
                offsetForRefIntoEvent,
                base[0],
            )?;
            let r = homopolymerAdjustment(
                Direction::Reverse,
                paddedReference,
                offsetForRefIntoEvent,
                base[0],
            )?;
            let forwards = computeBQDModelForStrandData(
                env,
                math,
                sampleLikelihoods,
                strandForward,
                f,
                gt,
                error,
                rates,
            )?;
            let reverse = computeBQDModelForStrandData(
                env,
                math,
                sampleLikelihoods,
                strandReverse,
                r,
                gt,
                error,
                rates,
            )?;
            let score = (forwards + reverse) * -0.1;
            output[indexForGT] = maximum(env, output[indexForGT], score)?;
        }
    }
    math.ops.check().map_err(|e| Failure(3, e.into()))?;
    Ok(output)
}

fn computeBQDModelForStrandData(
    env: &mut JNIEnv,
    math: &Log10Math,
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
            let j = item.getIndexInLikelihoodsObject() as usize;
            (matrix.rows()[gt][j], matrix.rows()[error][j])
        };
        let contribution = if g == 0.0 && e == 0.0 {
            0.0
        } else {
            -10.0 * math.approximateLog10SumLog10(e + rates[0], g + rates[1])
        };
        cumulativeProbReadForErrorAllele[i] =
            cumulativeProbReadForErrorAllele[i - 1] + contribution;
        cumulativeProbGenotype[i] = cumulativeProbGenotype[i - 1] + -10.0 * g;
        if item.hasValidBaseQuality() {
            totalBaseQuality += f64::from(item.getBaseQuality(env)?);
            denominator += 1;
        }
        let count = if denominator == 0 { 1 } else { denominator };
        adjusted[i] = maximum(
            env,
            0.0,
            (totalBaseQuality / f64::from(count)) * PHRED_SCALED_ADJUSTMENT_FOR_BQ_SCORE
                - homopolymerAdjustment,
        )?;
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
    env: &mut JNIEnv,
    math: &Log10Math,
    ploidy: i32,
    matrix: LikelihoodMatrix,
    alleles: &[GlobalRef],
    baseline: &[f64],
    reads: &mut [DragenReadContainer],
    snipAprioriHet: f64,
    indelAprioriHet: f64,
    maxEffectiveDepthForHetAdjustment: i32,
) -> HtsResult<Vec<f64>> {
    let mut output = emptyArray(env, ploidy, matrix, alleles)?;
    let reference = &alleles[0];
    for (foreign, allele) in alleles.iter().enumerate() {
        // Deliberately include symbolic alleles, as in 4.7.0.0.
        let isIndel = length(env, allele)? != length(env, reference)?;
        let adjustment = if foreign == 0 {
            0.0
        } else {
            (if isIndel {
                indelAprioriHet
            } else {
                snipAprioriHet
            }) * -0.1
        };
        let thresholds = computeCriticalValues(env, reads, adjustment)?;
        for gt in 0..alleles.len() {
            if gt == foreign {
                continue;
            }
            let indexForGT = homozygous(env, ploidy, gt)?;
            let mut best = computeFRDModelForStrandData(
                env,
                math,
                matrix,
                gt,
                foreign,
                reads,
                Some(false),
                &thresholds.criticalThresholdsTotal,
            )?;
            for strand in [Some(true), None] {
                let next = computeFRDModelForStrandData(
                    env,
                    math,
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
                    index::alleleCountsToIndex(env, 2, [(x as i32, 1), (y as i32, 1)].into_iter())
                        .map_err(|e| Failure(3, e))? as usize;
                let mixture = *baseline
                    .get(closest)
                    .ok_or_else(|| Failure(3, "java.lang.ArrayIndexOutOfBoundsException".into()))?
                    - -math.ops.log10(0.5);
                let depth = matrix.evidenceCount();
                let cap = env
                    .call_static_method(
                        "java/lang/Math",
                        "min",
                        "(II)I",
                        &[depth.into(), maxEffectiveDepthForHetAdjustment.into()],
                    )?
                    .i()?;
                let value =
                    mixture + (score - mixture) * ((f64::from(cap) * 1.0) / f64::from(depth));
                value + best[1]
            } else {
                best[0]
            };
            output[indexForGT] = maximum(env, output[indexForGT], adjusted)?;
        }
    }
    math.ops.check().map_err(|e| Failure(3, e.into()))?;
    Ok(output)
}

fn computeFRDModelForStrandData(
    env: &mut JNIEnv,
    math: &Log10Math,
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
            let i = c.getIndexInLikelihoodsObject() as usize;
            let f = cutoff(c, i);
            let g = matrix.rows()[gt][i];
            fAlleleProbRatio += math.ops.pow10(f - math.approximateLog10SumLog10(f, g));
            fAlleleProbDenom += 1.0;
        }
        // An empty selected strand intentionally gives Math.min(NaN, 0.5).
        let beta = env
            .call_static_method(
                "java/lang/Math",
                "min",
                "(DD)D",
                &[(fAlleleProbRatio / fAlleleProbDenom).into(), 0.5f64.into()],
            )?
            .d()?;
        let logBeta = math.ops.log10(beta);
        let logOther = math.ops.log10(1.0 - beta);
        let mut cumulative = 0.0;
        for c in reads {
            if c.wasFilteredByHMM() {
                continue;
            }
            let i = c.getIndexInLikelihoodsObject() as usize;
            let g = matrix.rows()[gt][i];
            cumulative += if predicate(c) {
                math.approximateLog10SumLog10(logBeta + cutoff(c, i), logOther + g)
            } else {
                g
            };
        }
        let local = maximum(env, f64::NEG_INFINITY, logProbFAllele + cumulative)?;
        if local > best[0] {
            best = [maximum(env, best[0], local)?, logProbFAllele];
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
    env: &mut JNIEnv,
    reads: &mut [DragenReadContainer],
    adjustment: f64,
) -> HtsResult<FRDCriticalThresholds> {
    env.with_local_frame(16, |env| {
        let set = env.new_object("java/util/HashSet", "()V", &[])?;
        for c in reads {
            let value = c.getPhredScaledMappingQuality(env)? * -0.1 + adjustment;
            c.setPhredPFValue(value);
            let number = env
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[value.into()],
                )?
                .l()?;
            let number = env.auto_local(number);
            env.call_method(&set, "add", "(Ljava/lang/Object;)Z", &[(&*number).into()])?;
        }
        let array = JObjectArray::from(
            env.call_method(&set, "toArray", "()[Ljava/lang/Object;", &[])?
                .l()?,
        );
        env.call_static_method(
            "java/util/Arrays",
            "sort",
            "([Ljava/lang/Object;)V",
            &[(&array).into()],
        )?;
        let len = env.get_array_length(&array)?;
        let mut values = Vec::with_capacity(len as usize);
        for i in 0..len {
            let obj = env.get_object_array_element(&array, i)?;
            let obj = env.auto_local(obj);
            values.push(env.call_method(&obj, "doubleValue", "()D", &[])?.d()?);
        }
        Ok(FRDCriticalThresholds {
            criticalThresholdsTotal: values,
        })
    })
}

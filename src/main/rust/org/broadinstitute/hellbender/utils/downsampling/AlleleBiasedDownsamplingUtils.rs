//! Allele-biased removal of informative reads for contamination filtering.
#![allow(non_snake_case)]
use crate::{instance_method::invoke, math_utils, reference_types::HtsResult};
use jni::{objects::GlobalRef, JNIEnv};

fn scoreAlleleCounts(counts: &[i32]) -> i32 {
    if counts.len() < 2 {
        return 0;
    }
    let mut sorted = counts.to_vec();
    sorted.sort_unstable();
    let max = sorted[sorted.len() - 1];
    let next = sorted[sorted.len() - 2];
    let rest = (math_utils::sum_ints(&sorted) as i32)
        .wrapping_sub(max)
        .wrapping_sub(next);
    max.wrapping_sub(next)
        .wrapping_add(rest)
        .min(next.wrapping_add(rest).wrapping_abs())
}

/// Enumerate pairs in allele order. Only a strictly lower score replaces the
/// best target, and an odd budget loses one read when split across two bins.
pub fn targetAlleleCounts(alleleCounts: &[i32], numReadsToRemove: i32) -> Vec<i32> {
    let mut bestScore = scoreAlleleCounts(alleleCounts);
    let mut best = alleleCounts.to_vec();
    let half = numReadsToRemove / 2;
    let mut candidate = best.clone();
    for i in 0..alleleCounts.len() {
        for j in i..alleleCounts.len() {
            candidate.copy_from_slice(alleleCounts);
            if i == j {
                candidate[i] = candidate[i].wrapping_sub(numReadsToRemove).max(0);
            } else {
                candidate[i] = candidate[i].wrapping_sub(half).max(0);
                candidate[j] = candidate[j].wrapping_sub(half).max(0);
            }
            let score = scoreAlleleCounts(&candidate);
            if score < bestScore {
                bestScore = score;
                best.copy_from_slice(&candidate);
            }
        }
    }
    best
}

/// Parallel slices represent the LinkedHashMap in allele-list order.
pub(crate) fn selectAlleleBiasedEvidence(
    env: &mut JNIEnv,
    alleles: &[GlobalRef],
    groups: &[Vec<usize>],
    contaminationFraction: f64,
) -> HtsResult<Vec<usize>> {
    let total = groups
        .iter()
        .fold(0i32, |n, g| n.wrapping_add(g.len() as i32));
    let budget = (f64::from(total) * contaminationFraction) as i32;
    // NO_CALL contributes to the budget but is removed before scoring.
    let noCall = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "NO_CALL",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;
    let noCall = env.auto_local(noCall);
    let mut included = Vec::with_capacity(groups.len());
    for (allele, group) in alleles.iter().zip(groups) {
        if !invoke!(
            env,
            &*noCall,
            "equals",
            "(Ljava/lang/Object;)Z",
            &[allele.as_obj().into()]
        )?
        .z()?
        {
            included.push(group);
        }
    }
    let counts: Vec<_> = included.iter().map(|g| g.len() as i32).collect();
    let targets = targetAlleleCounts(&counts, budget);
    let mut removed = Vec::new();
    for (group, target) in included.into_iter().zip(targets) {
        let count = group.len() as i32 - target;
        if count > 0 {
            downsampleElements(env, group, count, &mut removed)?;
        }
    }
    Ok(removed)
}

fn downsampleElements(
    env: &mut JNIEnv,
    group: &[usize],
    remove: i32,
    out: &mut Vec<usize>,
) -> HtsResult<()> {
    if remove >= group.len() as i32 {
        out.extend_from_slice(group);
    } else if remove > 0 {
        // Only partial removals consume the shared Commons Math WELL stream.
        for index in math_utils::sampleIndicesWithoutReplacement(env, group.len() as i32, remove)? {
            out.push(group[index as usize]);
        }
    }
    Ok(())
}

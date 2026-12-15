//! The two strand counts correspond to forward and reverse reads.
#![allow(non_snake_case)]
use jni::{
    errors::{Error, Result},
    JNIEnv,
};
pub(crate) fn combineAttributeMap(
    env: &mut JNIEnv,
    combined: &mut [Option<Vec<i32>>],
    sample: Vec<Option<Vec<i32>>>,
) -> Result<()> {
    for (slot, counts) in combined.iter_mut().zip(sample) {
        let Some(mut counts) = counts else { continue };
        if let Some(previous) = slot {
            for i in 0..2 {
                if i >= previous.len() || i >= counts.len() {
                    env.throw_new(
                        "java/lang/IndexOutOfBoundsException",
                        format!(
                            "Index {i} out of bounds for length {}",
                            previous.len().min(counts.len())
                        ),
                    )?;
                    return Err(Error::JavaException);
                }
                previous[i] = previous[i].wrapping_add(counts[i]);
            }
        } else {
            if counts.len() == 1 {
                env.throw_new(
                    "java/lang/IndexOutOfBoundsException",
                    "Index 1 out of bounds for length 1",
                )?;
                return Err(Error::JavaException);
            }
            counts.truncate(2);
            *slot = Some(counts);
        }
    }
    Ok(())
}
pub(crate) fn makeRawAnnotationString(combined: &[Option<Vec<i32>>]) -> String {
    let mut output = String::new();
    for item in combined {
        if !output.is_empty() {
            output.push('|')
        }
        for (index, value) in item.as_deref().unwrap_or(&[0, 0]).iter().enumerate() {
            if index > 0 {
                output.push(',');
            }
            output.push_str(&value.to_string());
        }
    }
    output
}

use crate::{
    allele_likelihoods::bestAllelesBreakingTies,
    per_allele_annotation::{Likelihoods, Variant},
    reference_types::{Failure, HtsResult},
};

const MIN_COUNT: i32 = 2;
const FORWARD: usize = 0;
const REVERSE: usize = 1;

pub(crate) fn computeSBAnnotation(
    env: &mut JNIEnv,
    vc: &Variant,
    likelihoods: &Likelihoods,
    is_reverse: impl FnMut(usize, usize) -> bool,
) -> HtsResult<String> {
    let mut combined = vec![None; vc.allele_rows.len()];
    getStrandCountsFromLikelihoodMap(env, vc, likelihoods, is_reverse, &mut combined, MIN_COUNT)?;
    Ok(makeRawAnnotationString(&combined))
}

fn getStrandCountsFromLikelihoodMap(
    env: &mut JNIEnv,
    vc: &Variant,
    likelihoods: &Likelihoods,
    mut is_reverse: impl FnMut(usize, usize) -> bool,
    combined: &mut [Option<Vec<i32>>],
    min_count: i32,
) -> HtsResult<()> {
    for (s, sample) in likelihoods.samples.iter().enumerate() {
        let matrix = sample.likelihoods;
        if matrix.numberOfAlleles() as usize != likelihoods.allele_count
            || matrix.evidenceCount() as usize != sample.evidence.len()
        {
            return Err(Failure(3, "allele likelihood matrix dimensions do not match evidence".into()));
        }
        let best = bestAllelesBreakingTies(env, matrix, likelihoods.reference, likelihoods.natural_log)?;
        let mut table = vec![None; combined.len()];
        for (r, ba) in best.enumerate() {
            if ba.isInformative() {
                if let Some(allele) = ba.allele {
                    updateTable(vc, allele, &mut table, || is_reverse(s, r));
                }
            }
        }
        if passesMinimumThreshold(&table, min_count) {
            combineAttributeMap(env, combined, table)?;
        }
    }
    Ok(())
}

fn updateTable(
    vc: &Variant,
    best_allele: usize,
    table: &mut [Option<Vec<i32>>],
    is_reverse: impl FnOnce() -> bool,
) {
    // Some alleles supported by the reads can be dropped before annotation.
    let Some(index) = vc.allele_rows.iter().position(|&a| a == best_allele) else {
        return;
    };
    let counts = table[index].get_or_insert_with(|| vec![0, 0]);
    let strand = if is_reverse() { REVERSE } else { FORWARD };
    counts[strand] = counts[strand].wrapping_add(1);
}

fn passesMinimumThreshold(table: &[Option<Vec<i32>>], min_count: i32) -> bool {
    let total = table.iter().flatten().fold(0i32, |n, v| {
        n.wrapping_add(v[FORWARD]).wrapping_add(v[REVERSE])
    });
    total > min_count
}

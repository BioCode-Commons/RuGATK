//! Interval subtraction and whole-dictionary territory.
#![allow(non_snake_case)]
use crate::genome_loc::GenomeLoc;
use crate::failure::HtsResult;
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn createSetFromSequenceDictionary(
    env: &mut JNIEnv,
    dict: &JObject,
) -> HtsResult<Vec<GenomeLoc>> {
    let n = env.call_method(dict, "size", "()I", &[])?.i()?;
    (0..n)
        .map(|idx| {
            env.with_local_frame(4, |env| -> HtsResult<_> {
                let record = env
                    .call_method(
                        dict,
                        "getSequence",
                        "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                        &[idx.into()],
                    )?
                    .l()?;
                let length = env
                    .call_method(&record, "getSequenceLength", "()I", &[])?
                    .i()?;
                Ok(GenomeLoc {
                    index: idx,
                    start: 1,
                    stop: length,
                    length,
                })
            })
        })
        .collect()
}
pub(crate) fn subtractRegions(included: Vec<GenomeLoc>, excluded: &[GenomeLoc]) -> Vec<GenomeLoc> {
    let mut output = Vec::new();
    let mut first = 0;
    for region in included {
        while first < excluded.len() && excluded[first].isBefore(region) {
            first += 1;
        }
        let mut start = i64::from(region.start);
        for &remove in &excluded[first..] {
            if region.isBefore(remove) {
                break;
            }
            if i64::from(remove.start) > start {
                output.push(GenomeLoc {
                    start: start as i32,
                    stop: remove.start - 1,
                    ..region
                });
            }
            start = start.max(i64::from(remove.stop) + 1);
            if start > i64::from(region.stop) {
                break;
            }
        }
        if start <= i64::from(region.stop) {
            output.push(GenomeLoc {
                start: start as i32,
                ..region
            });
        }
    }
    output
}

/// Count stack operations as in GenomeLocSortedSet.subtractRegions. Take excluded
/// locations from a slice and keep the right remainder below the left on the stack.
pub(crate) fn subtractRegionsWithProgress(
    mut included: Vec<GenomeLoc>,
    mut excluded: &[GenomeLoc],
    mut progress: impl FnMut(i32) -> HtsResult<()>,
) -> HtsResult<Vec<GenomeLoc>> {
    let mut output = Vec::new();
    let mut i = 0i32;
    included.reverse();
    while let Some(&region) = included.last() {
        let Some(&remove) = excluded.first() else {
            output.extend(included.into_iter().rev());
            break;
        };
        if region == GenomeLoc::UNMAPPED && remove == GenomeLoc::UNMAPPED {
            included.pop();
        } else if region.overlapsP(remove) {
            included.pop();
            included.extend(region.subtract(remove));
        } else if region.isBefore(remove) {
            output.push(region);
            included.pop();
        } else {
            excluded = &excluded[1..];
        }
        if i % 10_000 == 0 {
            progress(i.wrapping_add(1))?;
        }
        i = i.wrapping_add(1);
    }
    Ok(output)
}

pub(crate) fn coveredSize(regions: &[GenomeLoc]) -> i64 {
    regions
        .iter()
        .map(|r| i64::from(r.stop.wrapping_sub(r.start).wrapping_add(1)))
        .sum()
}

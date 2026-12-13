//! Interval subtraction and whole-dictionary territory.
#![allow(non_snake_case)]
use crate::genome_loc::GenomeLoc;
use crate::reference_types::HtsResult;
use jni::{objects::JObject, JNIEnv};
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

pub(crate) fn coveredSize(regions: &[GenomeLoc]) -> i64 {
    regions
        .iter()
        .map(|r| i64::from(r.stop.wrapping_sub(r.start).wrapping_add(1)))
        .sum()
}

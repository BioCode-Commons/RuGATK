//! Construction of a coordinate-sorted snapshot of records using SAM sequence order.
#![allow(non_snake_case)]
use crate::copy_number_argument_validation_utils::illegalArgument;
use crate::{
    copy_number_argument_validation_utils::validateIntervals, reference_types::HtsResult,
    simple_interval::Locatable,
};
use jni::{objects::JObject, JNIEnv};
use std::collections::HashMap;

pub(crate) fn sortRecords<T: Locatable + Clone>(
    env: &mut JNIEnv,
    records: &[T],
    dictionary: &JObject,
) -> HtsResult<Vec<T>> {
    let mut sorted = records.to_vec();
    prepareRecords(env, &mut sorted, dictionary, true)?;
    Ok(sorted)
}

// File constructors must reject unsorted records, while list constructors sort them.
pub(crate) fn prepareRecords<T: Locatable>(
    env: &mut JNIEnv,
    records: &mut [T],
    dictionary: &JObject,
    sort: bool,
) -> HtsResult<()> {
    // Resolve names through HTSJDK, including sequence aliases. Do not cache across snapshots.
    let mut contigs = HashMap::new();
    for record in records.iter() {
        let name = record
            .getContig()
            .ok_or_else(|| illegalArgument("Null object is not allowed here."))?;
        if contigs.contains_key(name) {
            continue;
        }
        let info = env.with_local_frame(6, |env| -> HtsResult<(i32, i32)> {
            let name = env.new_string(name)?;
            let sequence = env
                .call_method(
                    dictionary,
                    "getSequence",
                    "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[(&name).into()],
                )?
                .l()?;
            if sequence.is_null() {
                return Ok((-1, 0));
            }
            Ok((
                env.call_method(&sequence, "getSequenceIndex", "()I", &[])?
                    .i()?,
                env.call_method(&sequence, "getSequenceLength", "()I", &[])?
                    .i()?,
            ))
        })?;
        if sort && info.0 == -1 && records.len() > 1 {
            return Err(illegalArgument(
                "Can't do comparison because Locatables' contigs not found in sequence dictionary",
            ));
        }
        contigs.insert(name.to_owned(), info);
    }
    if sort {
        records.sort_by_key(|r| (contigs[r.getContig().unwrap()].0, r.getStart(), r.getEnd()));
    }
    validateIntervals(records, &contigs, !sort)
}

//! Construction of a coordinate-sorted snapshot of records using SAM sequence order.
#![allow(non_snake_case)]
use crate::copy_number_argument_validation_utils::illegalArgument;
#[cfg(feature = "htsjdk-jni")]
use crate::{
    copy_number_argument_validation_utils::validateIntervals, reference_types::HtsResult,
    simple_interval::Locatable,
};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};
#[cfg(feature = "htsjdk-jni")]
use std::collections::HashMap;

#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "jvm-free")]
pub fn getShardedCollectionSortOrder(
    collections: &[crate::simple_interval_collection::SimpleIntervalCollection],
) -> crate::failure::HtsResult<Vec<usize>> {
    use crate::{locatable_metadata::LocatableMetadata, variant_walker_base_native::internal};
    let first = collections
        .first()
        .ok_or_else(|| illegalArgument("The list must contain at least one collection."))?;
    let metadata = first.getMetadata();
    if collections.iter().any(|c| c.getMetadata() != metadata) {
        return Err(illegalArgument(
            "The collections must have the same metadata.",
        ));
    }
    let dict = metadata.getSequenceDictionary();
    let mut order: Vec<usize> = (0..collections.len()).collect();
    if collections.iter().any(|c| c.getRecords().is_empty()) {
        return Err(internal("Index 0 out of bounds for length 0"));
    }
    let key = |i: &crate::simple_interval::SimpleInterval| {
        (
            dict.getSequenceIndex(i.getContig()),
            i.getStart(),
            i.getEnd(),
        )
    };
    order.sort_by_key(|&i| key(&collections[i].getRecords()[0]));
    // Every shard has already passed validateIntervals. Only its junction with
    // the next shard can invalidate the sorted concatenation.
    let mut overlap = None;
    for pair in order.windows(2) {
        let a = collections[pair[0]].getRecords().last().unwrap();
        let b = &collections[pair[1]].getRecords()[0];
        if key(a) >= key(b) {
            return Err(illegalArgument(
                "Records were not strictly sorted in dictionary order.",
            ));
        }
        if a.getContig() == b.getContig() && a.getEnd() >= b.getStart() && overlap.is_none() {
            overlap = Some((a, b));
        }
    }
    if let Some((a, b)) = overlap {
        return Err(illegalArgument(format!(
            "Records contain at least two overlapping intervals: {a} and {b}"
        )));
    }
    Ok(order)
}

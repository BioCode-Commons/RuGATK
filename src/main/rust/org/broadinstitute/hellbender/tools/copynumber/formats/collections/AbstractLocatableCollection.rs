//! Construction of a coordinate-sorted snapshot of records using SAM sequence order.
#![allow(non_snake_case)]
use crate::copy_number_argument_validation_utils::illegalArgument;

// File constructors must reject unsorted records, while list constructors sort them.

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

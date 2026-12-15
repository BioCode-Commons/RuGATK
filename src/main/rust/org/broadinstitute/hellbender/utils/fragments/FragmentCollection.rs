#![allow(non_snake_case)]
use crate::{
    assembly_based_caller_utils::AssemblyRead,
    reference_types::{Failure, HtsResult},
};
use std::collections::HashMap;
/// The overlapping pairs of FragmentCollection.create, in second-read order.
pub(crate) fn create(reads: &[AssemblyRead], sample: &[usize]) -> HtsResult<Vec<(usize, usize)>> {
    let mut last = -1;
    let mut pending = HashMap::new();
    let mut pairs = Vec::new();
    for &i in sample {
        let entry = &reads[i];
        let read = &entry.read;
        if read.start < last {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: FragmentUtils.create assumes that the incoming objects are ordered by SAMRecord alignment start, but saw a read {} with alignment start {} before the previous start {}",read.getName(),read.start,last)));
        }
        last = read.start;
        if entry.mateStart == 0 || entry.mateStart > read.end {
            continue;
        }
        if let Some(j) = pending.remove(read.getName()) {
            pairs.push((j, i));
        } else {
            pending.insert(read.getName(), i);
        }
    }
    Ok(pairs)
}

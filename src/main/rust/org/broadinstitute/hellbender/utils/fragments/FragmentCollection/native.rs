//! FragmentCollection.create(ReadPileup). Return the two indexes in
//! arrival order. A name can be paired again after its pair was removed.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    locus_walker_context::PileupElement,
    queryname_sam::exception,
};
use std::collections::HashMap;

pub(crate) fn create(
    rows: &[PileupElement],
    mut pair: impl FnMut(usize, usize),
) -> HtsResult<()> {
    let mut pending = HashMap::new();
    // ReadPileup.sortedIterator performs a stable sort by alignment start.
    // The output still follows the original sample order.
    let key = |i: usize| rows[i].read.as_ref().map_or(-1, |r| r.start);
    let sorted = (1..rows.len()).all(|i| key(i - 1) <= key(i));
    let mut order = if sorted { Vec::new() } else { (0..rows.len()).collect::<Vec<_>>() };
    if !sorted {
        order.sort_by_key(|&i| key(i));
    }
    let mut last = -1;
    for rank in 0..rows.len() {
        let i = if sorted { rank } else { order[rank] };
        let p = &rows[i];
        let read = p.read.as_ref().ok_or("Missing read for overlap detection")?;
        if read.start < last {
            return Err(exception("java.lang.IllegalArgumentException", format!(
                "FragmentUtils.create assumes that the incoming objects are ordered by SAMRecord alignment start, but saw a read {} with alignment start {} before the previous start {last}",
                read.name, read.start
            )));
        }
        last = read.start;
        if read.canOverlapMate {
            if let Some(j) = pending.remove(read.name.as_str()) {
                pair(j, i);
            } else {
                pending.insert(read.name.as_str(), i);
            }
        }
    }
    Ok(())
}

/// FragmentCollection.create(List<GATKRead>), restricted to the indices
/// consumed by cleanOverlappingReadPairs. Unlike the ReadPileup overload,
/// the incoming records must already be ordered by alignment start.
pub(crate) fn createFromReads(
    reads: &[ruhtsjdk::htsjdk::samtools::SAMRecord],
) -> HtsResult<Vec<(usize, usize)>> {
    createFromIndexedReads(reads.iter().enumerate())
}

pub(crate) fn createFromIndexedReads<'a>(
    reads: impl IntoIterator<Item = (usize, &'a ruhtsjdk::htsjdk::samtools::SAMRecord)>,
) -> HtsResult<Vec<(usize, usize)>> {
    use crate::{queryname_sam::sam_error, read_walker_native::library::mate_unmapped};
    let mut pending = HashMap::new();
    let mut pairs = Vec::new();
    let mut last = -1;
    for (i, read) in reads {
        let start = read.getAlignmentStart();
        if start < last {
            return Err(exception("java.lang.IllegalArgumentException", format!(
                "FragmentUtils.create assumes that the incoming objects are ordered by SAMRecord alignment start, but saw a read {} with alignment start {start} before the previous start {last}",
                read.getReadName().unwrap_or("null")
            )));
        }
        last = start;
        if !read.getReadPairedFlag() || mate_unmapped(read)
            || read.getMateAlignmentStart() > read.getAlignmentEnd().map_err(sam_error)?
        {
            continue;
        }
        let name = read.getReadName();
        if let Some(j) = pending.remove(&name) {
            pairs.push((j, i));
        } else {
            pending.insert(name, i);
        }
    }
    Ok(pairs)
}

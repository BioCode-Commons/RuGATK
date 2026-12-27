//! Dictionary-based interval operations for local assembly shards.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

/// The argument is dictionary-sorted upstream. Only group consecutive runs,
/// as in IntervalUtils.groupIntervalsByContig; never regroup through a map.
pub fn groupIntervalsByContig(
    sortedIntervals: &[SimpleInterval],
) -> impl Iterator<Item = &[SimpleInterval]> {
    sortedIntervals.chunk_by(|a, b| a.getContig() == b.getContig())
}

/// The caller supplies nonnegative padding. Convert to dictionary indices
/// before sorting, clip flanks to contig boundaries, then merge with ALL.
pub fn getIntervalsWithFlanks(
    intervals: &[SimpleInterval],
    basePairs: i32,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<Vec<SimpleInterval>> {
    let mut locations = Vec::with_capacity(intervals.len());
    for loc in intervals {
        let name = loc.getContig();
        let seq = dictionary.getSequence(name).ok_or_else(|| Failure(2,
            format!("org.broadinstitute.hellbender.exceptions.UserException$MalformedGenomeLoc: Badly formed genome unclippedLoc: Contig {name} given as location, but this contig isn't present in the Fasta sequence dictionary")))?;
        let (start, stop) = if basePairs == 0 {
            (loc.getStart(), loc.getEnd())
        } else {
            let start = loc.getStart().wrapping_sub(basePairs).max(1);
            let stop = loc
                .getEnd()
                .wrapping_add(basePairs)
                .min(seq.getSequenceLength());
            if start > seq.getSequenceLength() || stop < 1 {
                // createGenomeLocOnContig returned null. A singleton passes
                // through sort and merge, then GenomeLocSortedSet.add(null)
                // drops it. With several sorted input intervals the null tail
                // instead fails in the JDK's first ascending run.
                if intervals.len() == 1 {
                    return Ok(Vec::new());
                }
                return Err(exception(
                    "java.lang.NullPointerException",
                    r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "a[runHi]" is null"#,
                ));
            }
            (start, stop)
        };
        locations.push((
            seq.getSequenceIndex(),
            start,
            stop,
            seq.getSequenceName().unwrap_or(name),
        ));
    }
    locations.sort_unstable_by_key(|&(rank, start, end, _)| (rank, start, end));
    let mut it = locations.into_iter().peekable();
    let mut merged = Vec::with_capacity(intervals.len());
    while let Some((rank, start, mut end, name)) = it.next() {
        while let Some(&(r, s, t, _)) = it.peek() {
            if r != rank || s > end.saturating_add(1) {
                break;
            }
            end = end.max(t);
            it.next();
        }
        merged.push(
            SimpleInterval::new(Some(name), start, end)
                .map_err(|e| exception(e.class, e.message))?,
        );
    }
    Ok(merged)
}

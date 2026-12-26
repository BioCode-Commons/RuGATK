//! Single-sample LocusWalker projection for consumers of aligned bases.
//! A pileup reduction is valid only for order-independent consumers that
//! discard deletion and skipped-reference elements and use no downsampling.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_utils_native::{getAdaptorBoundary, isBaseInsideAdaptor},
    read_walker_native::{mapped, Predicate, ReadsPathDataSource},
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{QueryInterval, SAMRecord};
use std::collections::{BTreeMap, HashMap};

pub(crate) const MAX_DEPTH_PER_SAMPLE_NAME: &str = "max-depth-per-sample";

pub(crate) trait LocusWalker {
    type Pileup: Default;
    fn emitEmptyLoci(&self) -> bool;
    fn addBase(&self, pileup: &mut Self::Pileup, base: u8, quality: i8);
    fn apply(
        &mut self,
        contig: &str,
        pos: i32,
        refBase: u8,
        pileup: &Self::Pileup,
    ) -> HtsResult<()>;
}

// A read cannot contribute to a locus before its alignment start. Finalize
// earlier pileups as soon as the next read arrives. Sparse storage avoids
// allocating space proportional to long N and D operations.
struct AlignmentContextIterator<'a, T: LocusWalker> {
    walker: &'a mut T,
    reference: &'a mut ReferenceContext,
    intervals: &'a [SimpleInterval],
    ranks: HashMap<&'a str, usize>,
    current: usize,
    position: i32,
    previous: Option<(usize, i32)>,
    pending: BTreeMap<i32, T::Pileup>,
    covered_shards: Option<Vec<bool>>,
    max_locatable_length: Option<i32>,
}

impl<T: LocusWalker> AlignmentContextIterator<'_, T> {
    fn flushBefore(&mut self, rank: usize, start: i32) -> HtsResult<()> {
        while let Some(region) = self.intervals.get(self.current) {
            let contig = region.getContig();
            let currentRank = self.ranks[contig];
            if (currentRank, self.position) >= (rank, start) {
                break;
            }
            let stop = if currentRank == rank {
                region.getEnd().min(start - 1)
            } else {
                region.getEnd()
            };
            let mut from = if self
                .covered_shards
                .as_ref()
                .is_some_and(|marks| !marks[self.current])
            {
                i64::from(stop) + 1
            } else {
                i64::from(self.position)
            };
            while from <= i64::from(stop) {
                let reference = self
                    .reference
                    .sequentialBases(contig, from, i64::from(stop))?;
                for &base in reference {
                    let pos = from as i32;
                    if let Some(pileup) = self.pending.remove(&pos) {
                        self.walker.apply(contig, pos, base, &pileup)?;
                    } else if self.walker.emitEmptyLoci() {
                        self.walker
                            .apply(contig, pos, base, &T::Pileup::default())?;
                    }
                    from += 1;
                }
            }
            if stop < region.getEnd() {
                self.position = stop + 1;
                break;
            }
            self.current += 1;
            if let Some(next) = self.intervals.get(self.current) {
                self.position = next.getStart();
            }
        }
        Ok(())
    }

    fn collectRead(&mut self, read: &SAMRecord) -> HtsResult<()> {
        if !mapped(read) {
            return Ok(());
        }
        let contig = read.getReferenceName();
        let Some(&rank) = self.ranks.get(contig) else {
            return Ok(());
        };
        let start = read.getAlignmentStart();
        if let Some(limit) = self.max_locatable_length {
            let end = read
                .getAlignmentEnd()
                .map_err(|e| Failure(3, e.to_string()))?;
            let size = end.wrapping_sub(start).wrapping_add(1);
            if size > limit {
                return Err(Failure(3,format!(
                    "org.broadinstitute.hellbender.exceptions.UserException: Max size of locatable exceeded. Max size is {limit}, but locatable size is {size}. Try increasing shard size and/or padding. Locatable: {} {contig}:{start}-{end}",
                    read.getReadName().unwrap_or("null"))));
            }
        }
        if self.previous.is_some_and(|prior| prior > (rank, start)) {
            return Err(Failure(
                69,
                "Locus traversal requires coordinate-sorted reads.".into(),
            ));
        }
        self.previous = Some((rank, start));
        // A Spark shuffle creates keys only for shards overlapped by at
        // least one accepted read. Mark the whole alignment span before
        // flushing any leading uncovered loci of a newly reached shard.
        if let Some(marks) = &mut self.covered_shards {
            let end = read
                .getAlignmentEnd()
                .map_err(|e| Failure(3, e.to_string()))?;
            for (shard, mark) in self.intervals.iter().zip(marks).skip(self.current) {
                let r = self.ranks[shard.getContig()];
                if r > rank || (r == rank && shard.getStart() > end) {
                    break;
                }
                if r == rank && shard.getEnd() >= start {
                    *mark = true;
                }
            }
        }
        self.flushBefore(rank, start)?;
        let boundary = getAdaptorBoundary(read)?;
        let mut index = self.current;
        let quals = read.getBaseQualities().unwrap_or_default();
        let bases = read.getReadBases().unwrap_or_default();
        // HTSJDK alignment blocks include M, = and X and advance the read
        // and reference offsets independently across clips, indels and skips.
        for block in read
            .getAlignmentBlocks()
            .map_err(|e| Failure(3, e.to_string()))?
        {
            let first = block.getReferenceStart();
            let last = first.wrapping_add(block.getLength()).wrapping_sub(1);
            while let Some(region) = self.intervals.get(index) {
                if region.getContig() != contig || region.getStart() > last {
                    break;
                }
                for pos in first.max(region.getStart())..=last.min(region.getEnd()) {
                    if isBaseInsideAdaptor(read, boundary, pos) {
                        continue;
                    }
                    let offset = (block.getReadStart() - 1 + (pos - first)) as usize;
                    let bounds = |length: usize| {
                        Failure(3,format!(
                        "java.lang.ArrayIndexOutOfBoundsException: Index {offset} out of bounds for length {length}"))
                    };
                    let qual = *quals.get(offset).ok_or_else(|| bounds(quals.len()))? as i8;
                    let base = *bases.get(offset).ok_or_else(|| bounds(bases.len()))?;
                    self.walker
                        .addBase(self.pending.entry(pos).or_default(), base, qual);
                }
                if region.getEnd() > last {
                    break;
                }
                index += 1;
            }
        }
        Ok(())
    }
}

pub(crate) fn traverse<T: LocusWalker>(
    walker: &mut T,
    source: &mut ReadsPathDataSource,
    reference: &mut ReferenceContext,
    intervals: &[SimpleInterval],
    regions: &[QueryInterval],
    unmapped: bool,
    filters: &mut [Predicate<'_>],
) -> HtsResult<()> {
    traverseShards(
        walker, source, reference, intervals, regions, unmapped, filters, false, None,
    )
    .map(|_| ())
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn traverseShards<T: LocusWalker>(
    walker: &mut T,
    source: &mut ReadsPathDataSource,
    reference: &mut ReferenceContext,
    intervals: &[SimpleInterval],
    regions: &[QueryInterval],
    unmapped: bool,
    filters: &mut [Predicate<'_>],
    shuffle: bool,
    max_locatable_length: Option<i32>,
) -> HtsResult<bool> {
    let Some(first) = intervals.first() else {
        return Ok(false);
    };
    let mut ranks = HashMap::new();
    for region in intervals {
        let rank = ranks.len();
        ranks.entry(region.getContig()).or_insert(rank);
    }
    let mut iter = AlignmentContextIterator {
        walker,
        reference,
        intervals,
        ranks,
        current: 0,
        position: first.getStart(),
        previous: None,
        pending: BTreeMap::new(),
        covered_shards: shuffle.then(|| vec![false; intervals.len()]),
        max_locatable_length,
    };
    source.traverse(
        regions,
        unmapped,
        filters,
        &mut iter,
        AlignmentContextIterator::collectRead,
    )?;
    iter.flushBefore(usize::MAX, 1)?;
    Ok(iter.previous.is_some())
}

//! PairWalker from GATK 4.7. The caller supplies reads after the usual
//! ReadWalker filters and delivers the resulting events to its own consumer.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    print_distant_mates::{isDistantMate, undoDistantMateAlterations, DISTANT_MATE_TAG},
    queryname_sam::{exception, sam_error},
    read_walker_native::mapped,
    simple_interval::{with_dictionary, IntervalError, SimpleInterval},
};
use crate::{hopscotch_collection::HopscotchEntry, hopscotch_set::HopscotchSet};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceDictionary};

pub trait PairConsumer {
    /// Only a final read-only consumer may leave BAM attributes deferred.
    /// Readers that mutate, retain or shallow-clone records keep the usual
    /// checked attribute access and the resulting array-sharing behavior.
    const FINAL_READ_ONLY: bool = false;

    fn apply(&mut self, read: SAMRecord, mate: SAMRecord) -> HtsResult<()>;
    /// An unmatched read remains in its original buffer during traversal completion.
    fn applyUnpaired(&mut self, read: &SAMRecord) -> HtsResult<()>;
}

pub struct RegionChecker<'a> {
    intervals: Vec<SimpleInterval>,
    dictionary: &'a SAMSequenceDictionary,
    currentInterval: usize,
}

impl<'a> RegionChecker<'a> {
    pub fn new(intervals: &[SimpleInterval], dictionary: &'a SAMSequenceDictionary) -> Self {
        Self {
            intervals: intervals.to_vec(),
            dictionary,
            currentInterval: 0,
        }
    }
    pub fn reset(&mut self) {
        self.currentInterval = 0;
    }

    pub fn isInInterval(&mut self, read: &SAMRecord) -> HtsResult<bool> {
        let Some(mut current) = self.intervals.get(self.currentInterval) else {
            return Ok(false);
        };
        if !mapped(read) {
            return Ok(false);
        }
        let contig = read.getReferenceName();
        if current.getContig() != contig {
            let id = self.dictionary.getSequenceIndex(contig);
            loop {
                let next = self.dictionary.getSequenceIndex(current.getContig());
                if next > id {
                    return Ok(false);
                }
                if next == id {
                    break;
                }
                self.currentInterval += 1;
                let Some(interval) = self.intervals.get(self.currentInterval) else {
                    return Ok(false);
                };
                current = interval;
            }
        }
        let start = read.getAlignmentStart();
        while current.getEnd() < start {
            self.currentInterval += 1;
            let Some(interval) = self.intervals.get(self.currentInterval) else {
                return Ok(false);
            };
            current = interval;
            if current.getContig() != contig {
                return Ok(false);
            }
        }
        Ok(current.getContig() == contig
            && current.getStart() <= read.getAlignmentEnd().map_err(sam_error)?)
    }
}

struct PairBufferEntry {
    read: SAMRecord,
    inInterval: bool,
    distantMate: bool,
}

impl PairBufferEntry {
    fn new(read: SAMRecord, inInterval: bool, finalReadOnly: bool) -> HtsResult<Self> {
        const DM: i16 = i16::from_le_bytes([DISTANT_MATE_TAG.as_bytes()[0], DISTANT_MATE_TAG.as_bytes()[1]]);
        // An inconclusive scan (including a present DM, CG or malformed
        // tag list) always goes through the original checked getter.
        let absent = finalReadOnly && read.pending_bam_tags_absent(&[DM]);
        let distantMate = !absent && isDistantMate(&read)?;
        let read = if distantMate {
            undoDistantMateAlterations(&read)?
        } else {
            read
        };
        Ok(Self {
            read,
            inInterval,
            distantMate,
        })
    }
}

impl HopscotchEntry for PairBufferEntry {
    type Key = str;
    fn toKey(&self) -> &str {
        self.read.getReadName().expect("validated read name")
    }
    fn keyHash(key: &str) -> i32 {
        String::keyHash(key)
    }
}

fn intervalError(err: IntervalError) -> Failure {
    exception(err.class, err.message)
}

pub struct PairWalker<'a, C> {
    pub intervalPadding: i32,
    pub consumer: C,
    regionChecker: Option<RegionChecker<'a>>,
    pairBufferSet: HopscotchSet<PairBufferEntry>,
    distantPairsProcessed: HopscotchSet<String>,
}

impl<'a, C: PairConsumer> PairWalker<'a, C> {
    pub fn new(consumer: C) -> Self {
        Self {
            intervalPadding: 1000,
            consumer,
            regionChecker: None,
            pairBufferSet: HopscotchSet::new(1_000_000),
            distantPairsProcessed: HopscotchSet::new(1_000_000),
        }
    }
    pub fn getDefaultReadFilters(&self) -> &'static [&'static str] {
        &[
            "WellformedReadFilter",
            "PrimaryLineReadFilter",
            "NotDuplicateReadFilter",
        ]
    }
    pub fn requiresReads(&self) -> bool {
        true
    }

    pub fn transformTraversalIntervals(
        &mut self,
        intervals: &[SimpleInterval],
        dictionary: &'a SAMSequenceDictionary,
    ) -> HtsResult<Vec<SimpleInterval>> {
        self.regionChecker = Some(RegionChecker::new(intervals, dictionary));
        let mut padded = Vec::with_capacity(intervals.len());
        let mut prevInterval: Option<SimpleInterval> = None;
        let lookup = |name: &str| {
            dictionary
                .getSequence(name)
                .map(|seq| seq.getSequenceLength())
        };
        for interval in intervals {
            let next =
                with_dictionary::expandWithinContig(interval, self.intervalPadding, Some(&lookup))
                    .map_err(intervalError)?;
            let Some(prev) = prevInterval.take() else {
                prevInterval = next;
                continue;
            };
            let cur = next.ok_or_else(|| {
                Failure(
                    69,
                    "PairWalker interval outside contig after expansion".into(),
                )
            })?;
            // The two conditions on start/end are identical in 4.7.0.0.
            // mergeWithContiguous does the actual check for a gap.
            if prev.getContig() == cur.getContig()
                && prev.getStart() <= cur.getEnd().wrapping_add(1)
            {
                prevInterval = Some(
                    prev.mergeWithContiguous(Some(&cur))
                        .map_err(intervalError)?,
                );
            } else {
                padded.push(prev);
                prevInterval = Some(cur);
            }
        }
        if let Some(prev) = prevInterval {
            padded.push(prev)
        }
        Ok(padded)
    }

    pub fn apply(&mut self, read: SAMRecord) -> HtsResult<()> {
        if !read.getReadPairedFlag() || read.isSecondaryOrSupplementary() {
            return self.consumer.applyUnpaired(&read);
        }
        let inInterval = match &mut self.regionChecker {
            None => true,
            Some(region) => region.isInInterval(&read)?,
        };
        let pb = PairBufferEntry::new(read, inInterval, C::FINAL_READ_ONLY)?;
        let name = pb
            .read
            .getReadName()
            .ok_or_else(|| Failure(69, "PairWalker requires read names".into()))?;
        let Some(mate) = self.pairBufferSet.take(name) else {
            self.pairBufferSet.add(pb)?;
            return Ok(());
        };
        if !(pb.inInterval || mate.inInterval) {
            return Ok(());
        }
        if pb.distantMate || mate.distantMate {
            if self.distantPairsProcessed.remove(name) {
                return Ok(());
            }
            self.distantPairsProcessed.add(name.to_owned())?;
        }
        self.consumer.apply(mate.read, pb.read)
    }

    /// As in PairWalker, keep the buffer intact through onTraversalSuccess.
    pub fn onTraversalSuccess(&mut self) -> HtsResult<usize> {
        let mut nUnpaired: usize = 0;
        for pb in self.pairBufferSet.iterator() {
            if pb.inInterval {
                self.consumer.applyUnpaired(&pb.read)?;
                nUnpaired += 1;
            }
        }
        Ok(nUnpaired)
    }
}

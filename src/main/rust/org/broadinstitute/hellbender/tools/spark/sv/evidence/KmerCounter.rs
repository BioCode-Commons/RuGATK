//! Count selected canonical k-mers in one read partition.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    hopscotch_collection::HopscotchEntry,
    hopscotch_map_spark::HopscotchMapSpark,
    hopscotch_unique_multi_map_spark::HopscotchUniqueMultiMapSpark,
    kmer_and_count::KmerAndCount,
    kmer_and_interval::KmerAndInterval,
    queryname_sam::sam_error,
    sv_kmer::SVKmer,
    sv_kmer_long::SVKmerLong,
    sv_kmerizer::SVKmerizer,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::{borrow::Borrow, cell::Cell, vec::IntoIter};

pub struct KmerCounter<'a> {
    kSize: i32,
    kmersPerPartitionGuess: i32,
    kmerMap: &'a HopscotchUniqueMultiMapSpark<KmerAndInterval>,
}

// The broadcast map is read-only. Only the count in the partition-local
// table can change through a shared lookup. Keep a single copy of its key.
struct CountEntry {
    key: SVKmerLong,
    count: Cell<i32>,
}

impl HopscotchEntry for CountEntry {
    type Key = SVKmerLong;

    fn toKey(&self) -> &Self::Key {
        &self.key
    }

    fn keyHash(key: &Self::Key) -> i32 {
        key.hashCode()
    }
}

impl<'a> KmerCounter<'a> {
    pub fn new(
        kSize: i32,
        kmersPerPartitionGuess: i32,
        kmerMap: &'a HopscotchUniqueMultiMapSpark<KmerAndInterval>,
    ) -> Self {
        Self {
            kSize,
            kmersPerPartitionGuess,
            kmerMap,
        }
    }

    // Both iterator-based partitions and replayed BAM streams count every
    // occurrence once, including keys that belong to multiple intervals.
    pub(crate) fn visitSelected(
        &self,
        record: &SAMRecord,
        mut visit: impl FnMut(SVKmerLong) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let bases = record
            .tryGetReadBases()
            .map_err(sam_error)?
            .unwrap_or_default();
        for kmer in SVKmerizer::canonicalStream(bases, self.kSize, SVKmerLong::default()) {
            // Even widths fail only upon reaching a complete, valid window.
            let kmer = kmer.map_err(|message| {
                Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
            })?;
            // An occurrence contributes once even when several intervals
            // share its key.
            if self.kmerMap.contains(&kmer) {
                visit(kmer)?;
            }
        }
        Ok(())
    }

    pub fn apply<R: Borrow<SAMRecord>>(
        &self,
        readItr: impl IntoIterator<Item = HtsResult<R>>,
    ) -> HtsResult<IntoIter<KmerAndCount>> {
        let mut counts = HopscotchMapSpark::<CountEntry>::new(self.kmersPerPartitionGuess);
        for read in readItr {
            let read = read?;
            let record: &SAMRecord = read.borrow();
            self.visitSelected(record, |kmer| {
                if let Some(entry) = counts.find(&kmer) {
                    entry.count.set(entry.count.get().wrapping_add(1));
                } else {
                    counts.add(CountEntry {
                        key: kmer,
                        count: Cell::new(1),
                    })?;
                }
                Ok(())
            })?;
        }
        // Preserve table traversal order and release the buckets before the
        // consumer reads the partition. setValue also permits wrapped counts.
        let mut result = Vec::with_capacity(counts.size());
        for entry in counts.iterator() {
            let mut item = KmerAndCount::withOne(entry.key);
            item.setValue(entry.count.get());
            result.push(item);
        }
        Ok(result.into_iter())
    }
}

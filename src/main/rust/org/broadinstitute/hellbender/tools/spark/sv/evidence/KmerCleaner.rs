//! Apply count bounds and remove keys associated with too many intervals.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult,
    hopscotch_set_spark::HopscotchSetSpark,
    hopscotch_unique_multi_map_spark::HopscotchUniqueMultiMapSpark,
    kmer_and_interval::KmerAndInterval,
    sv_kmer_long::SVKmerLong,
};

pub struct KmerCleaner {
    kmerMultiMap: HopscotchUniqueMultiMapSpark<KmerAndInterval>,
}

impl KmerCleaner {
    pub fn new(
        kmerCountItr: impl IntoIterator<Item = (KmerAndInterval, i32)>,
        kmersPerPartitionGuess: i32,
        minKmerCount: i32,
        maxKmerCount: i32,
        maxIntervalsPerKmer: i32,
    ) -> HtsResult<Self> {
        let mut kmerMultiMap = HopscotchUniqueMultiMapSpark::new(kmersPerPartitionGuess);
        for (entry, count) in kmerCountItr {
            if count >= minKmerCount && count <= maxKmerCount {
                kmerMultiMap.add(entry)?;
            }
        }

        // Hash-table iteration determines removal order. Each removal can
        // move the last entry of a collision chain into the vacated slot.
        let mut uniqueKmers = HopscotchSetSpark::<SVKmerLong>::new(kmerMultiMap.size() as i32);
        for entry in kmerMultiMap.iterator() {
            uniqueKmers.add(entry.getKey())?;
        }
        for kmer in uniqueKmers.iterator() {
            // The first match past the limit suffices to reject this key.
            if maxIntervalsPerKmer < 0
                || kmerMultiMap.findEach(kmer).nth(maxIntervalsPerKmer as usize).is_some()
            {
                // As in removeEach, recheck the replaced slot before
                // progressing to the next surviving entry in this chain.
                while kmerMultiMap.remove(kmer) {}
            }
        }
        Ok(Self { kmerMultiMap })
    }

    pub fn iterator(&self) -> impl Iterator<Item = &KmerAndInterval> {
        self.kmerMultiMap.iterator()
    }
}

//! Assign each read to the distinct intervals encountered in k-mer order.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    hopscotch_unique_multi_map_spark::HopscotchUniqueMultiMapSpark,
    kmer_and_interval::KmerAndInterval,
    qname_and_interval::QNameAndInterval,
    queryname_sam::sam_error,
    sv_kmer_long::SVKmerLong,
    sv_kmerizer::SVKmerizer,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct QNameIntervalFinder<'a> {
    kSize: i32,
    kmerMap: &'a HopscotchUniqueMultiMapSpark<KmerAndInterval>,
}

impl<'a> QNameIntervalFinder<'a> {
    pub fn new(
        kSize: i32,
        kmerMap: &'a HopscotchUniqueMultiMapSpark<KmerAndInterval>,
    ) -> Self {
        Self { kSize, kmerMap }
    }

    pub fn apply<'r>(
        &self,
        read: &'r SAMRecord,
    ) -> HtsResult<impl ExactSizeIterator<Item = QNameAndInterval> + 'r> {
        // FindBreakpointEvidenceSpark applies its read filters upstream.
        let mut intervals = Vec::new();
        let bases = read.tryGetReadBases().map_err(sam_error)?.unwrap_or_default();
        for kmer in SVKmerizer::canonicalStream(bases, self.kSize, SVKmerLong::default()) {
            let kmer = kmer.map_err(|message| {
                Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
            })?;
            for entry in self.kmerMap.findEach(&kmer) {
                let intervalId = entry.getValue();
                if !intervals.contains(&intervalId) {
                    intervals.push(intervalId);
                }
            }
        }
        // A missing name is never dereferenced when there were no matches.
        let qName = match read.getReadName() {
            Some(name) => name,
            None if intervals.is_empty() => "",
            None => return Err(Failure(3,
                "java.lang.NullPointerException: Cannot invoke \"String.getBytes()\" because \"qName\" is null".into()
            )),
        };
        Ok(intervals.into_iter().map(move |id| QNameAndInterval::new(qName, id)))
    }
}

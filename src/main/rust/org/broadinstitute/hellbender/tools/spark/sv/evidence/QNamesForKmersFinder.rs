//! Report each selected k-mer occurrence with its original read name.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    hopscotch_unique_multi_map_spark::HopscotchUniqueMultiMapSpark,
    kmer_and_interval::KmerAndInterval,
    queryname_sam::sam_error,
    sv_kmer_long::SVKmerLong,
    sv_kmerizer::SVKmerizer,
    sv_read_filter::SVReadFilter,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct QNamesForKmersFinder<'a> {
    kSize: i32,
    kmerMultiMap: &'a HopscotchUniqueMultiMapSpark<KmerAndInterval>,
}

impl<'a> QNamesForKmersFinder<'a> {
    // Both SVReadFilter predicates below are independent of its parameters.
    pub fn new(
        kSize: i32,
        kmerMultiMap: &'a HopscotchUniqueMultiMapSpark<KmerAndInterval>,
    ) -> Self {
        Self { kSize, kmerMultiMap }
    }

    pub fn apply<'r>(
        &self,
        read: &'r SAMRecord,
    ) -> HtsResult<impl ExactSizeIterator<Item = (SVKmerLong, Option<&'r str>)> + 'r> {
        // The name is common to the whole result. Store only the matching
        // keys, including repeated windows, and share the borrowed name.
        let mut results = Vec::new();
        if SVReadFilter::notJunk(read) && SVReadFilter::isPrimaryLine(read) {
            let bases = read.tryGetReadBases().map_err(sam_error)?.unwrap_or_default();
            for kmer in SVKmerizer::canonicalStream(bases, self.kSize, SVKmerLong::default()) {
                let kmer = kmer.map_err(|message| {
                    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
                })?;
                if self.kmerMultiMap.contains(&kmer) {
                    results.push(kmer);
                }
            }
        }
        let name = if results.is_empty() { None } else { read.getReadName() };
        Ok(results.into_iter().map(move |key| (key, name)))
    }
}

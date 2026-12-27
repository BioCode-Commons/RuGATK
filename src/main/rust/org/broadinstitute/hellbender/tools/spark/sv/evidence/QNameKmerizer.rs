//! Emit a count of one per retained k-mer occurrence for each matching interval.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    hopscotch_set_spark::HopscotchSetSpark,
    hopscotch_unique_multi_map_spark::HopscotchUniqueMultiMapSpark,
    kmer_and_interval::KmerAndInterval,
    qname_and_interval::QNameAndInterval,
    queryname_sam::sam_error,
    sv_dust_filtered_kmerizer::SVDUSTFilteredKmerizer,
    sv_kmer_long::SVKmerLong,
    sv_read_filter::SVReadFilter,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct QNameKmerizer<'a> {
    qNameAndIntervalMultiMap: &'a HopscotchUniqueMultiMapSpark<QNameAndInterval>,
    kmersToIgnore: &'a HopscotchSetSpark<SVKmerLong>,
    kSize: i32,
    maxDUSTScore: i32,
    tupleList: Vec<(KmerAndInterval, i32)>,
}

impl<'a> QNameKmerizer<'a> {
    // Both SVReadFilter predicates used here are independent of its settings.
    pub fn new(
        qNameAndIntervalMultiMap: &'a HopscotchUniqueMultiMapSpark<QNameAndInterval>,
        kmersToIgnore: &'a HopscotchSetSpark<SVKmerLong>,
        kSize: i32,
        maxDUSTScore: i32,
    ) -> Self {
        Self {
            qNameAndIntervalMultiMap,
            kmersToIgnore,
            kSize,
            maxDUSTScore,
            tupleList: Vec::new(),
        }
    }

    pub fn apply(
        &mut self,
        read: &SAMRecord,
    ) -> HtsResult<impl ExactSizeIterator<Item = (KmerAndInterval, i32)> + '_> {
        // An unmapped primary mate can still contribute to a known template.
        if !SVReadFilter::notJunk(read) || !SVReadFilter::isPrimaryLine(read) {
            return Ok(self.tupleList[..0].iter().copied());
        }
        self.tupleList.clear();
        let Some(qName) = read.getReadName() else {
            return Ok(self.tupleList.iter().copied());
        };
        let mut names = self.qNameAndIntervalMultiMap.findEach(qName);
        let Some(first) = names.next() else {
            return Ok(self.tupleList.iter().copied());
        };
        // Construct the stream only on a match. DUST and canonicalization
        // validate at separate points, including when every window is masked.
        let bases = read.tryGetReadBases().map_err(sam_error)?.unwrap_or_default();
        let kmers = SVDUSTFilteredKmerizer::canonicalStream(
            bases, self.kSize, self.maxDUSTScore, SVKmerLong::default(),
        )
        .map_err(|message| Failure(3, format!(
            "org.broadinstitute.hellbender.exceptions.GATKException: {message}"
        )))?;
        for kmer in kmers {
            let kmer = kmer.map_err(|message| {
                Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
            })?;
            if !self.kmersToIgnore.contains(&kmer) {
                self.tupleList.push((KmerAndInterval::new(kmer, first.getIntervalId()), 1));
            }
        }
        // The bases and ignore set do not change between matches. Reuse the
        // first interval's filtered order, retaining duplicates and strand.
        let perInterval = self.tupleList.len();
        for name in names {
            self.tupleList.reserve(perInterval);
            for i in 0..perInterval {
                let kmer = self.tupleList[i].0.getKey();
                self.tupleList.push((KmerAndInterval::new(kmer, name.getIntervalId()), 1));
            }
        }
        Ok(self.tupleList.iter().copied())
    }
}

//! GATK 4.7.0.0 ReadsContext for native, indexed local BAM traversal.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_data_source::GATKDataSource,
    indexed_bam_source::{
        read_filtering_iterator_native::ReadFilteringIterator,
        sam_reader_querying_iterator_native::SamReaderQueryingIterator,
    },
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceDictionary};

pub(crate) use crate::indexed_bam_source::IndexedBam as ReadsDataSource;
type ReadFilter = fn(&SAMRecord, &SAMSequenceDictionary) -> HtsResult<bool>;

#[derive(Default)]
pub struct ReadsContext<'a> {
    dataSource: Option<&'a mut ReadsDataSource>,
    interval: Option<&'a SimpleInterval>,
    readFilter: Option<ReadFilter>,
}

impl<'a> ReadsContext<'a> {
    pub(crate) fn new(
        dataSource: Option<&'a mut ReadsDataSource>,
        interval: Option<&'a SimpleInterval>,
        readFilter: Option<ReadFilter>,
    ) -> Self {
        Self {
            dataSource,
            interval,
            readFilter,
        }
    }

    /// ReadsContext(ReadsContext, SimpleInterval). Reborrow the same reader
    /// so two contexts cannot accidentally open overlapping live cursors.
    pub fn withInterval<'b>(&'b mut self, interval: Option<&'b SimpleInterval>) -> ReadsContext<'b> {
        ReadsContext::new(self.dataSource.as_deref_mut(), interval, self.readFilter)
    }

    pub fn hasBackingDataSource(&self) -> bool {
        self.dataSource.is_some()
    }

    pub fn getInterval(&self) -> Option<&SimpleInterval> {
        self.interval
    }

    pub fn iterator(&mut self) -> HtsResult<Box<dyn Iterator<Item = HtsResult<SAMRecord>> + '_>> {
        self.iteratorForInterval(self.interval)
    }

    pub fn iteratorForInterval(
        &mut self,
        interval: Option<&SimpleInterval>,
    ) -> HtsResult<Box<dyn Iterator<Item = HtsResult<SAMRecord>> + '_>> {
        self.iteratorForIntervals(interval.as_slice())
    }

    /// Use the precise union of requested loci. This avoids decoding the
    /// same alignment repeatedly and never adds uncovered gaps to the query.
    pub(crate) fn iteratorForIntervals(
        &mut self,
        intervals: &[&SimpleInterval],
    ) -> HtsResult<Box<dyn Iterator<Item = HtsResult<SAMRecord>> + '_>> {
        let Some(data) = self
            .dataSource
            .as_deref_mut()
            .filter(|_| !intervals.is_empty())
        else {
            return Ok(Box::new(std::iter::empty()));
        };
        let filter = self.readFilter
            .map(|test| data.sharedHeader().map(|header| (test, header)))
            .transpose()?;
        if let [region] = intervals {
            // A Java ReadsContext represents exactly one interval. Query
            // before constructing the filter, and prefetch through both
            // iterators before exposing any passing read to apply().
            let query = SamReaderQueryingIterator::fromQuery(data.query(region)?)?;
            if let Some((test, header)) = filter {
                let reads = ReadFilteringIterator::new(query, move |read| {
                    test(read, header.getSequenceDictionary())
                })?;
                return Ok(Box::new(reads));
            }
            return Ok(Box::new(query));
        }
        // A batched query combines independent loci. A record from a later
        // locus must not be prefetched as part of an earlier context. Keep
        // the streaming union here and use the single-locus path for replay.
        let query = data.queryIntervals(intervals)?;
        let Some((test, header)) = filter else {
            return Ok(Box::new(query));
        };
        Ok(Box::new(query.filter_map(move |item| {
            let read = match item {
                Ok(read) => read,
                Err(e) => return Some(Err(e)),
            };
            match test(&read, header.getSequenceDictionary()) {
                Ok(false) => None,
                Err(e) => Some(Err(e)),
                Ok(true) => Some(Ok(read)),
            }
        })))
    }
}

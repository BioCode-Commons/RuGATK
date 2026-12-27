//! GATK 4.7.0.0 ReadsContext for native, indexed local BAM traversal.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_data_source::GATKDataSource,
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
        let filter = self.readFilter;
        let header = filter.map(|_| data.sharedHeader()).transpose()?;
        let query = if let [region] = intervals {
            data.query(region)?
        } else {
            data.queryIntervals(intervals)?
        };
        Ok(Box::new(query.filter_map(move |item| {
            let read = match item {
                Ok(read) => read,
                Err(e) => return Some(Err(e)),
            };
            if let (Some(test), Some(header)) = (filter, &header) {
                match test(&read, header.getSequenceDictionary()) {
                    Ok(false) => return None,
                    Err(e) => return Some(Err(e)),
                    Ok(true) => {}
                }
            }
            Some(Ok(read))
        })))
    }
}

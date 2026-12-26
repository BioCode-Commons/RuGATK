//! GATK 4.7.0.0 ReadsContext for native, indexed local BAM traversal.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        FactorySamReader, QueryInterval, SAMRecord, SAMSequenceDictionary, SamInputResource,
        SamReader, SamReaderFactory, SamReaderFactoryOption, ValidationStringency,
    },
};
use std::path::PathBuf;

type ReadFilter = fn(&SAMRecord, &SAMSequenceDictionary) -> HtsResult<bool>;

pub(crate) struct ReadsDataSource {
    reader: FactorySamReader<'static>,
    path: PathBuf,
}

impl ReadsDataSource {
    pub(crate) fn open(input: &str, index: Option<&str>) -> HtsResult<Self> {
        let source = HtsPath::new(input).map_err(user)?;
        let path = source.toPath().map_err(user)?;
        if !path.exists() {
            return Err(user(format!(
                "Couldn't read file. Error was: {input} with exception: Cannot read non-existent file: {}",
                source.getURIString()
            )));
        }
        if !path
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("bam"))
        {
            return Err(Failure(
                69,
                "Native ReadsContext currently accepts local BAM only".into(),
            ));
        }
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::SILENT);
        factory.enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES]);
        let reader = if let Some(index) = index {
            let mut resource = SamInputResource::ofPath(path);
            let index = HtsPath::new(index).map_err(user)?;
            resource.indexPath(index.toPath().map_err(user)?);
            factory.openResource(resource)
        } else {
            factory.openPath(path)
        }
        .map_err(user)?;
        Ok(Self {
            reader,
            path: std::path::absolute(path).map_err(user)?,
        })
    }

    pub(crate) fn getSequenceDictionary(&self) -> HtsResult<&SAMSequenceDictionary> {
        Ok(self
            .reader
            .getFileHeader()
            .ok_or_else(|| user("No BAM header"))?
            .getSequenceDictionary())
    }

    pub(crate) fn close(mut self) -> HtsResult<()> {
        self.reader.close().map_err(user)
    }
}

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
        if !data.reader.hasIndex() {
            return Err(user(format!(
                "Cannot query reads data source by interval unless all files are indexed\nPlease index all input files:\n\nsamtools index {}\n",
                data.path.display()
            )));
        }
        let filter = self.readFilter;
        let header = data
            .reader
            .getSharedFileHeader()
            .ok_or_else(|| user("No BAM header"))?;
        let query = if let [region] = intervals {
            data.reader.queryOverlappingSequence(
                region.getContig(),
                region.getStart(),
                region.getEnd(),
            )
        } else {
            let mut raw = Vec::with_capacity(intervals.len());
            for i in intervals {
                raw.push(
                    QueryInterval::new(
                        header.getSequenceIndex(i.getContig()),
                        i.getStart(),
                        i.getEnd(),
                    )
                    .map_err(user)?,
                );
            }
            data.reader
                .queryOverlapping(&QueryInterval::optimizeIntervals(&mut raw))
        }
        .map_err(user)?;
        Ok(Box::new(query.filter_map(move |item| {
            let read = match item {
                Ok(read) => read,
                Err(e) => return Some(Err(Failure(3, e.to_string()))),
            };
            if let Some(test) = filter {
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

//! Single local BAM backend used by ReadsContext. Independent interval queries
//! reuse the reader and its cached index. A bounded scan consumes the mapped
//! interval union before opening an optional query for reads without a position.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    gatk_data_source::GATKDataSource,
    reads_data_source::ReadsDataSource,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        FactorySamReader, QueryInterval, SAMFileHeader, SAMRecord, SAMSequenceDictionary,
        SamInputResource, SamReadIterator, SamReader, SamReaderFactory, SamReaderFactoryOption,
        ValidationStringency,
    },
};
use std::{ops::ControlFlow, path::PathBuf, sync::Arc};

pub struct IndexedBam {
    reader: FactorySamReader<'static>,
    path: PathBuf,
    intervalsForTraversal: Vec<SimpleInterval>,
    traverseUnmapped: bool,
    closed: bool,
}

pub struct Reads<'a>(SamReadIterator<'a>);

impl Iterator for Reads<'_> {
    type Item = HtsResult<SAMRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        self.0.next().map(|read| read.map_err(|e| Failure(3, e.to_string())))
    }
}

impl IndexedBam {
    pub fn open(input: &str, index: Option<&str>) -> HtsResult<Self> {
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
            intervalsForTraversal: Vec::new(),
            traverseUnmapped: false,
            closed: false,
            path: std::path::absolute(path).map_err(user)?,
        })
    }

    pub(crate) fn sharedHeader(&self) -> HtsResult<Arc<SAMFileHeader>> {
        self.reader.getSharedFileHeader().ok_or_else(|| user("No BAM header"))
    }

    // Preserve the existing consuming helpers used by ReadsContext clients.
    pub(crate) fn getSequenceDictionary(&self) -> HtsResult<&SAMSequenceDictionary> {
        ReadsDataSource::getSequenceDictionary(self)
    }

    pub(crate) fn close(mut self) -> HtsResult<()> {
        ReadsDataSource::close(&mut self)
    }

    fn raiseExceptionForMissingIndex(&self, reason: &str) -> Failure {
        user(format!(
            "{reason}\nPlease index all input files:\n\nsamtools index {}\n",
            self.path.display()
        ))
    }

    fn requireIndex(&self) -> HtsResult<()> {
        if !self.isQueryableByInterval() {
            return Err(self.raiseExceptionForMissingIndex(
                "Cannot query reads data source by interval unless all files are indexed",
            ));
        }
        Ok(())
    }

    fn convertSimpleIntervalToQueryInterval(
        dictionary: &SAMSequenceDictionary,
        interval: &SimpleInterval,
    ) -> HtsResult<QueryInterval> {
        let name = interval.getContig();
        let index = dictionary.getSequenceIndex(name);
        if index == -1 {
            return Err(user(format!("Contig {name} not present in reads sequence dictionary")));
        }
        QueryInterval::new(index, interval.getStart(), interval.getEnd()).map_err(user)
    }

    fn prepareQueryIntervals<'a>(
        dictionary: &SAMSequenceDictionary,
        intervals: impl ExactSizeIterator<Item = &'a SimpleInterval>,
    ) -> HtsResult<Vec<QueryInterval>> {
        let mut raw = Vec::with_capacity(intervals.len());
        for interval in intervals {
            raw.push(Self::convertSimpleIntervalToQueryInterval(dictionary, interval)?);
        }
        Ok(QueryInterval::optimizeIntervals(&mut raw))
    }

    pub(crate) fn queryIntervals(&mut self, intervals: &[&SimpleInterval]) -> HtsResult<Reads<'_>> {
        self.requireIndex()?;
        let query = Self::prepareQueryIntervals(self.getSequenceDictionary()?, intervals.iter().copied())?;
        self.reader.queryOverlapping(&query).map(Reads).map_err(user)
    }
}

impl GATKDataSource<SAMRecord> for IndexedBam {
    type Query<'r> = Reads<'r>;

    fn query(&mut self, interval: &SimpleInterval) -> HtsResult<Reads<'_>> {
        self.requireIndex()?;
        let region = Self::convertSimpleIntervalToQueryInterval(self.getSequenceDictionary()?, interval)?;
        self.reader.queryOverlapping(&[region]).map(Reads).map_err(user)
    }

    fn iterator<B>(
        &mut self,
        mut visit: impl FnMut(SAMRecord) -> HtsResult<ControlFlow<B>>,
    ) -> HtsResult<ControlFlow<B>> {
        // RuHTSJDK borrows the reader for the life of the iterator. Do not open
        // a second handle or materialize records to concatenate the two streams.
        if !self.traversalIsBounded() {
            for read in Reads(self.reader.iterator().map_err(user)?) {
                if let ControlFlow::Break(value) = visit(read?)? {
                    return Ok(ControlFlow::Break(value));
                }
            }
        } else {
            if !self.intervalsForTraversal.is_empty() {
                let intervals = Self::prepareQueryIntervals(
                    self.getSequenceDictionary()?,
                    self.intervalsForTraversal.iter(),
                )?;
                for read in Reads(self.reader.queryOverlapping(&intervals).map_err(user)?) {
                    if let ControlFlow::Break(value) = visit(read?)? {
                        return Ok(ControlFlow::Break(value));
                    }
                }
            }
            if self.traverseUnmapped {
                for read in self.queryUnmapped()? {
                    if let ControlFlow::Break(value) = visit(read?)? {
                        return Ok(ControlFlow::Break(value));
                    }
                }
            }
        }
        Ok(ControlFlow::Continue(()))
    }
}

impl ReadsDataSource for IndexedBam {
    fn setTraversalBounds(
        &mut self,
        intervals: &[SimpleInterval],
        traverseUnmapped: bool,
    ) -> HtsResult<()> {
        self.intervalsForTraversal.clear();
        self.intervalsForTraversal.extend_from_slice(intervals);
        self.traverseUnmapped = traverseUnmapped;
        if self.traversalIsBounded() && !self.isQueryableByInterval() {
            return Err(self.raiseExceptionForMissingIndex(
                "Traversal by intervals was requested but some input files are not indexed.",
            ));
        }
        Ok(())
    }

    fn traversalIsBounded(&self) -> bool {
        !self.intervalsForTraversal.is_empty() || self.traverseUnmapped
    }

    fn isQueryableByInterval(&self) -> bool {
        self.reader.hasIndex()
    }

    fn queryUnmapped(&mut self) -> HtsResult<Reads<'_>> {
        self.requireIndex()?;
        self.reader.queryUnmapped().map(Reads).map_err(user)
    }

    fn getHeader(&self) -> HtsResult<&SAMFileHeader> {
        self.reader.getFileHeader().ok_or_else(|| user("No BAM header"))
    }

    fn supportsSerialIteration(&self) -> bool {
        true
    }

    fn close(&mut self) -> HtsResult<()> {
        if !self.closed {
            self.reader.close().map_err(user)?;
            self.closed = true;
        }
        Ok(())
    }
}

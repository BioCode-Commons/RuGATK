//! Single local alignment backend used by ReadsContext. Independent queries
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
        util::IOUtil, BAMIndexError, BAMFileReaderError, SamReaderError, ValidationStringency,
    },
};
use std::{ops::ControlFlow, path::{Path, PathBuf}, sync::Arc};

#[path = "../../utils/iterators/SamReaderQueryingIterator/indexed.rs"]
pub mod sam_reader_querying_iterator_native;
#[path = "../../utils/iterators/ReadFilteringIterator/native.rs"]
pub mod read_filtering_iterator_native;

pub struct IndexedBam {
    reader: FactorySamReader<'static>,
    path: PathBuf,
    missingIndex: Option<PathBuf>,
    intervalsForTraversal: Vec<SimpleInterval>,
    traverseUnmapped: bool,
    closed: bool,
    preserveReaderExceptions: bool,
}

pub struct Reads<'a> {
    inner: SamReadIterator<'a>,
    preserveReaderExceptions: bool,
}

impl<'a> Reads<'a> {
    fn open(
        result: Result<SamReadIterator<'a>, SamReaderError>,
        preserveReaderExceptions: bool,
    ) -> HtsResult<Self> {
        let inner = result.map_err(|err| {
            if preserveReaderExceptions { crate::queryname_sam::reader_error(err) } else { user(err) }
        })?;
        Ok(Self { inner, preserveReaderExceptions })
    }
}

impl Iterator for Reads<'_> {
    type Item = HtsResult<SAMRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        self.inner.next().map(|read| read.map_err(|err| {
            if self.preserveReaderExceptions {
                crate::queryname_sam::reader_error(err)
            } else {
                Failure(3, err.to_string())
            }
        }))
    }
}

impl IndexedBam {
    pub fn open(input: &str, index: Option<&str>) -> HtsResult<Self> {
        let source = HtsPath::new(input).map_err(user)?;
        Self::openBam(&source, index, None)
    }

    pub(crate) fn openWithOptions(
        input: &str,
        index: Option<&str>,
        reference: Option<&Path>,
        stringency: Option<ValidationStringency>,
        cacheIndex: bool,
    ) -> HtsResult<Self> {
        let source = HtsPath::new(input).map_err(user)?;
        Self::openBam(&source, index, Some((reference, stringency, cacheIndex)))
    }

    fn openBam(
        source: &HtsPath,
        index: Option<&str>,
        options: Option<(Option<&Path>, Option<ValidationStringency>, bool)>,
    ) -> HtsResult<Self> {
        let (reader, missingIndex) = Self::openReader(source, index, options)?;
        let path = source.toPath().map_err(user)?;
        Ok(Self {
            reader,
            intervalsForTraversal: Vec::new(),
            traverseUnmapped: false,
            closed: false,
            preserveReaderExceptions: options.is_some(),
            path: std::path::absolute(path).map_err(user)?,
            missingIndex,
        })
    }

    // Single-source and merged variant queries use identical reader setup.
    // Merged queries retain each index path in ReadsPathDataSource instead.
    pub(crate) fn openReader(
        source: &HtsPath,
        index: Option<&str>,
        options: Option<(Option<&Path>, Option<ValidationStringency>, bool)>,
    ) -> HtsResult<(FactorySamReader<'static>, Option<PathBuf>)> {
        let preserveReaderExceptions = options.is_some();
        let (reference, stringency, cacheIndex) =
            options.unwrap_or((None, Some(ValidationStringency::SILENT), true));
        let cram = source.isCram();
        if preserveReaderExceptions && cram && reference.is_none() {
            return Err(user("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
        }
        let path = source.toPath().map_err(user)?;
        if preserveReaderExceptions {
            // ReadsPathDataSource translates only the input readability check
            // to CouldNotReadInputFile. Reader exceptions keep their type.
            IOUtil::assertFileIsReadable(path).map_err(|err| user(format!(
                "Couldn't read file. Error was: {} with exception: {err}", path.display(),
            )))?;
        } else if !path.exists() {
            let input = source.getRawInputString();
            return Err(user(format!(
                "Couldn't read file. Error was: {input} with exception: Cannot read non-existent file: {}",
                source.getURIString()
            )));
        }
        if !preserveReaderExceptions && !path
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("bam"))
        {
            return Err(Failure(
                69,
                "Native ReadsContext currently accepts local BAM only".into(),
            ));
        }
        let mut factory = SamReaderFactory::makeDefault();
        // CRAMFileReader accepts null validation stringency. SAMUtils
        // raises or reports CRAM validation errors only for STRICT/LENIENT.
        // SAM and BAM instead reject null while decoding their header.
        if cram {
            factory.referenceSequenceNullable(reference).map_err(user)?;
            factory.setValidationStringency(stringency.unwrap_or(ValidationStringency::SILENT));
        } else {
            factory.setValidationStringency(stringency.ok_or_else(|| Failure(
                3, "java.lang.IllegalArgumentException: null validationStringency not allowed".into(),
            ))?);
        }
        if cacheIndex {
            factory.enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES]);
        }
        let mut missingIndex = None;
        let reader = if let Some(index) = index {
            let mut resource = SamInputResource::ofPath(path);
            let index = HtsPath::new(index).map_err(user)?;
            let index = index.toPath().map_err(user)?;
            resource.indexPath(index);
            let opened = factory.openResource(resource);
            // HTSJDK opens an explicit CRAI immediately. Preserve the IO
            // cause only on an actual open failure, before output creation.
            if cram && matches!(&opened, Err(ruhtsjdk::htsjdk::samtools::SamReaderFactoryError::Reader(
                SamReaderError::Io(error))) if error.kind() == std::io::ErrorKind::NotFound)
                && matches!(index.try_exists(), Ok(false))
            {
                let cause = format!("java.io.FileNotFoundException: {} (No such file or directory)", index.display());
                return Err(crate::queryname_sam::exception(
                    "htsjdk.samtools.util.RuntimeIOException", format!("{cause}\nCaused by: {cause}"),
                ));
            }
            // An explicit BAI is opened lazily. A missing path can still
            // permit an empty traversal, just as File.lastModified() == 0.
            if preserveReaderExceptions && source.isBam() && opened.is_ok() && index.try_exists().is_ok_and(|v| !v) {
                missingIndex = Some(index.to_owned());
                if let (Ok(idx), Ok(bam)) = (std::path::absolute(index), std::path::absolute(path)) {
                    eprintln!("WARNING: BAM index file {} is older than BAM {}", idx.display(), bam.display());
                }
            }
            opened
        } else {
            factory.openPath(path)
        }
        .map_err(|err| {
            if preserveReaderExceptions {
                crate::queryname_sam::exception(err.className(), err)
            } else {
                user(err)
            }
        })?;
        Ok((reader, missingIndex))
    }

    pub(crate) fn isCram(&self) -> bool {
        self.path.extension().is_some_and(|ext| ext.eq_ignore_ascii_case("cram"))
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

    #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
    pub(crate) fn queryWithReadAhead(
        &mut self, interval: &SimpleInterval,
    ) -> HtsResult<sam_reader_querying_iterator_native::SamReaderQueryingIterator<'_>> {
        sam_reader_querying_iterator_native::SamReaderQueryingIterator::fromQuery(self.query(interval)?)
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
        Reads::open(self.reader.queryOverlapping(&query), self.preserveReaderExceptions)
    }
}

impl GATKDataSource<SAMRecord> for IndexedBam {
    type Query<'r> = Reads<'r>;

    fn query(&mut self, interval: &SimpleInterval) -> HtsResult<Reads<'_>> {
        self.requireIndex()?;
        let region = Self::convertSimpleIntervalToQueryInterval(self.getSequenceDictionary()?, interval)?;
        let rows = self.reader.queryOverlapping(&[region]);
        if let (Some(index), Err(error)) = (&self.missingIndex, &rows) {
            if let Some(failure) = missingIndexError(index, error) {
                return Err(failure);
            }
        }
        Reads::open(rows, self.preserveReaderExceptions)
    }

    fn iterator<B>(
        &mut self,
        mut visit: impl FnMut(SAMRecord) -> HtsResult<ControlFlow<B>>,
    ) -> HtsResult<ControlFlow<B>> {
        // RuHTSJDK borrows the reader for the life of the iterator. Do not open
        // a second handle or materialize records to concatenate the two streams.
        if !self.traversalIsBounded() {
            for read in Reads::open(self.reader.iterator(), self.preserveReaderExceptions)? {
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
                for read in Reads::open(self.reader.queryOverlapping(&intervals), self.preserveReaderExceptions)? {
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
        Reads::open(self.reader.queryUnmapped(), self.preserveReaderExceptions)
    }

    fn getHeader(&self) -> HtsResult<&SAMFileHeader> {
        self.reader.getFileHeader().ok_or_else(|| user("No BAM header"))
    }

    fn supportsSerialIteration(&self) -> bool {
        true
    }

    fn close(&mut self) -> HtsResult<()> {
        if !self.closed {
            if self.preserveReaderExceptions {
                // ReadsPathDataSource marks the reader closed before the
                // close attempt and wraps a checked IOException only.
                self.closed = true;
                return self.reader.close().map_err(|err| match err {
                    SamReaderError::Io(_) | SamReaderError::Bam(BAMFileReaderError::Io(_)) => {
                        crate::queryname_sam::exception(
                            "org.broadinstitute.hellbender.exceptions.GATKException",
                            "Error closing SAMReader",
                        )
                    }
                    other => crate::queryname_sam::reader_error(other),
                });
            }
            self.reader.close().map_err(user)?;
            self.closed = true;
        }
        Ok(())
    }
}


/// Keep the original failure priority. A missing index need not be opened
/// at all on an empty traversal, and a format error can precede I/O.
pub(crate) fn missingIndexError(index: &std::path::Path, error: &SamReaderError) -> Option<Failure> {
    let cause = match error {
        SamReaderError::Bam(BAMFileReaderError::Index(BAMIndexError::Io(cause)))
        | SamReaderError::Index(BAMIndexError::Io(cause))
        | SamReaderError::Bam(BAMFileReaderError::Io(cause))
        | SamReaderError::Io(cause) => cause,
        _ => return None,
    };
    (cause.kind() == std::io::ErrorKind::NotFound).then(|| crate::queryname_sam::exception(
        error.className(), format!("{0}\nCaused by: java.nio.file.NoSuchFileException: {0}", index.display()),
    ))
}

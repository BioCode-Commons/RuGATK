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
        FactorySamReader, SAMFileHeader, SAMRecord, SAMSequenceDictionary,
        SamInputResource, SamReader, SamReaderFactory, SamReaderFactoryOption,
        util::IOUtil, BAMIndexError, BAMFileReaderError, SamReaderError, ValidationStringency,
    },
};
use std::{ops::ControlFlow, path::{Path, PathBuf}, sync::Arc};

#[path = "../../utils/iterators/SamReaderQueryingIterator.rs"]
pub mod sam_reader_querying_iterator_native;
#[path = "../../utils/iterators/SAMRecordToReadIterator.rs"]
pub mod sam_record_to_read_iterator;
#[path = "../../utils/iterators/ReadFilteringIterator.rs"]
pub mod read_filtering_iterator_native;

use sam_reader_querying_iterator_native::{
    convertSimpleIntervalToQueryInterval, prepareMappedIntervals,
};
pub use sam_record_to_read_iterator::SAMRecordToReadIterator as Reads;

/// ReadsPathDataSource wraps the path's readability check before opening
/// the format reader. An existing directory is not a malformed SAM file.
pub(crate) fn require_readable(path: &Path) -> HtsResult<()> {
    IOUtil::assertFileIsReadable(path).map_err(|err| Failure(
        2, format!("Couldn't read file. Error was: {} with exception: {err}", path.display()),
    ))
}

// FileInputStream and NIO use different exception classes and messages
// for the same lookup failure. Preserve the original operation's errno.
#[derive(Clone, Copy, PartialEq, Eq)]
enum IndexLookupFailure {
    Missing,
    NonDirectory,
    NameTooLong,
    LinkLoop,
}

impl IndexLookupFailure {
    fn from_io(error: &std::io::Error) -> Option<Self> {
        use std::io::ErrorKind::{NotADirectory, NotFound};
        match error.kind() {
            NotFound => Some(Self::Missing),
            NotADirectory => Some(Self::NonDirectory),
            // Linux x86-64 and arm64 use ENAMETOOLONG=36 and ELOOP=40.
            #[cfg(all(target_os = "linux", any(target_arch = "x86_64", target_arch = "aarch64")))]
            _ => match error.raw_os_error() {
                Some(36) => Some(Self::NameTooLong),
                Some(40) => Some(Self::LinkLoop),
                _ => None,
            },
            #[cfg(not(all(target_os = "linux", any(target_arch = "x86_64", target_arch = "aarch64"))))]
            _ => None,
        }
    }

    fn reason(self) -> &'static str {
        match self {
            Self::Missing => "No such file or directory",
            Self::NonDirectory => "Not a directory",
            Self::NameTooLong => "File name too long",
            Self::LinkLoop => "Too many levels of symbolic links",
        }
    }
}

/// Consult metadata only after the reader has attempted to open the source.
fn unavailableIndex(index: &Path) -> Option<IndexLookupFailure> {
    IndexLookupFailure::from_io(&index.metadata().err()?)
}

pub(crate) fn explicitCramIndexCause(
    index: &Path,
    error: &ruhtsjdk::htsjdk::samtools::SamReaderFactoryError,
) -> Option<String> {
    use ruhtsjdk::htsjdk::samtools::SamReaderFactoryError;
    let SamReaderFactoryError::Reader(SamReaderError::Io(io)) = error else { return None };
    let failure = IndexLookupFailure::from_io(io)?;
    // Do not attribute an error opening the source to a valid index.
    if unavailableIndex(index) != Some(failure) { return None; }
    Some(format!("java.io.FileNotFoundException: {} ({})", index.display(), failure.reason()))
}

/// BAM opens the index lazily. File.lastModified() returns zero for
/// either lookup failure, so an unbounded read can still succeed.
pub(crate) fn warnUnavailableBamIndex(path: &Path, index: &Path) -> bool {
    if unavailableIndex(index).is_none() { return false; }
    if let (Ok(idx), Ok(bam)) = (std::path::absolute(index), std::path::absolute(path)) {
        eprintln!("WARNING: BAM index file {} is older than BAM {}", idx.display(), bam.display());
    }
    true
}

pub struct IndexedBam {
    reader: FactorySamReader<'static>,
    path: PathBuf,
    missingIndex: Option<PathBuf>,
    intervalsForTraversal: Vec<SimpleInterval>,
    traverseUnmapped: bool,
    closed: bool,
    preserveReaderExceptions: bool,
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
        let index = index.map(HtsPath::new).transpose().map_err(user)?;
        if options.is_some_and(|(reference, _, _)| reference.is_none()) && source.isCram() {
            return Err(user("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
        }
        let path = source.toPath().map_err(crate::gatk_path::inputPathFailure)?;
        let index = index.as_ref().map(IOPath::toPath).transpose()
            .map_err(crate::gatk_path::inputPathFailure)?;
        let (reader, missingIndex) = Self::openReader(source, index, options)?;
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
        index: Option<&Path>,
        options: Option<(Option<&Path>, Option<ValidationStringency>, bool)>,
    ) -> HtsResult<(FactorySamReader<'static>, Option<PathBuf>)> {
        let preserveReaderExceptions = options.is_some();
        let (reference, stringency, cacheIndex) =
            options.unwrap_or((None, Some(ValidationStringency::SILENT), true));
        let cram = source.isCram();
        let path = source.toPath().map_err(crate::gatk_path::inputPathFailure)?;
        require_readable(path)?;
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
            resource.indexPath(index);
            let opened = factory.openResource(resource);
            // HTSJDK opens an explicit CRAI immediately. Preserve the IO
            // cause only on an actual open failure, before output creation.
            if cram {
                if let Some(cause) = opened.as_ref().err().and_then(|e| explicitCramIndexCause(index, e)) {
                    return Err(crate::queryname_sam::exception(
                        "htsjdk.samtools.util.RuntimeIOException", format!("{cause}\nCaused by: {cause}"),
                    ));
                }
            }
            // An explicit BAI is opened lazily. A missing path can still
            // permit an empty traversal, just as File.lastModified() == 0.
            if preserveReaderExceptions && source.isBam() && opened.is_ok() && warnUnavailableBamIndex(path, index) {
                missingIndex = Some(index.to_owned());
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

    #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
    pub(crate) fn queryWithReadAhead(
        &mut self, interval: &SimpleInterval,
    ) -> HtsResult<sam_reader_querying_iterator_native::SamReaderQueryingIterator<'_>> {
        sam_reader_querying_iterator_native::SamReaderQueryingIterator::fromQuery(self.query(interval)?)
    }

    pub(crate) fn queryIntervals(&mut self, intervals: &[&SimpleInterval]) -> HtsResult<Reads<'_>> {
        self.requireIndex()?;
        let query = prepareMappedIntervals(self.getSequenceDictionary()?, intervals.iter().copied())?;
        Reads::open(self.reader.queryOverlapping(&query), self.preserveReaderExceptions)
    }
}

impl GATKDataSource<SAMRecord> for IndexedBam {
    type Query<'r> = Reads<'r>;

    fn query(&mut self, interval: &SimpleInterval) -> HtsResult<Reads<'_>> {
        self.requireIndex()?;
        let region = convertSimpleIntervalToQueryInterval(self.getSequenceDictionary()?, interval)?;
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
            // Keep the two passes separate here: a visitor can break on the
            // last mapped record before an unmapped query is opened.
            if !self.intervalsForTraversal.is_empty() {
                let intervals = prepareMappedIntervals(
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
    let (cause, fromIndex) = match error {
        // Both BAI cache modes use HTSJDK's memory-mapped file buffer.
        // Linux rejects mapping a directory with ENODEV. The positional
        // reader instead encounters EISDIR at the first read of the magic.
        #[cfg(target_os = "linux")]
        SamReaderError::Bam(BAMFileReaderError::Index(BAMIndexError::Io(cause)))
            if cause.kind() == std::io::ErrorKind::IsADirectory
                && index.extension().is_some_and(|ext| ext.eq_ignore_ascii_case("bai")) =>
        {
            return Some(crate::queryname_sam::exception(
                error.className(), "No such device\nCaused by: java.io.IOException: No such device",
            ));
        }
        SamReaderError::Bam(BAMFileReaderError::Index(BAMIndexError::Io(cause)))
        | SamReaderError::Index(BAMIndexError::Io(cause)) => (cause, true),
        SamReaderError::Bam(BAMFileReaderError::Io(cause))
        | SamReaderError::Io(cause) => (cause, false),
        _ => return None,
    };
    let failure = IndexLookupFailure::from_io(cause)?;
    // An unqualified I/O failure can also come from the reads file.
    // A typed index error already identifies the failing operation.
    if !fromIndex && unavailableIndex(index) != Some(failure) {
        return None;
    }
    let (class, message) = match failure {
        IndexLookupFailure::Missing => ("NoSuchFileException", index.display().to_string()),
        IndexLookupFailure::LinkLoop => ("FileSystemException", format!(
            "{}: {} or unable to access attributes of symbolic link", index.display(), failure.reason(),
        )),
        _ => ("FileSystemException", format!("{}: {}", index.display(), failure.reason())),
    };
    Some(crate::queryname_sam::exception(
        error.className(), format!("{message}\nCaused by: java.nio.file.{class}: {message}"),
    ))
}

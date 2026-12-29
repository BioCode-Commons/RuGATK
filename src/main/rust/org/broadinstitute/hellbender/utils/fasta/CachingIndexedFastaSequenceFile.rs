//! Indexed reference cache shared by native reference consumers.
#![allow(non_snake_case)]

use crate::{base_utils::convertIUPACtoN, failure::{Failure, HtsResult}};
use std::borrow::Cow;
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        reference::{
            ReferenceSequence, ReferenceSequenceFile, ReferenceSequenceFileFactory as Fasta,
        },
        util::{GZIIndex, IOUtil, StringUtil},
    },
};
use std::path::Path;

pub const DEFAULT_CACHE_SIZE: i64 = 1_000_000;

fn uri(path: &Path) -> String {
    path.to_str()
        .and_then(|raw| HtsPath::new(raw).ok())
        .map(|p| p.getURIString().to_owned())
        .unwrap_or_else(|| path.display().to_string())
}

// CachingIndexedFastaSequenceFile requires a dictionary even if HTSJDK
// could open an indexed FASTA without one.
pub fn checkFastaPath(path: &Path) -> HtsResult<()> {
    if !path.exists() {
        return Err(Failure(
            2,
            format!("The specified fasta file ({}) does not exist.", uri(path)),
        ));
    }
    let fai = Fasta::getFastaIndexFileName(path);
    let dict = Fasta::getDefaultDictionaryForReferenceSequence(path)
        .map_err(|e| Failure(3, e.toString()))?;
    for (kind, companion) in [("index", fai), ("dict", dict)] {
        if !companion.exists() {
            return Err(Failure(2, format!(
                "Fasta {kind} file {} for reference {} does not exist. Please see https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format for help creating it.",
                uri(&companion), uri(path)
            )));
        }
    }
    if IOUtil::isBlockCompressedWithExtension(path, true).map_err(|e| {
        Failure(
            2,
            format!(
                "Couldn't read file. Error was: Couldn't open fasta file: {}. with exception: {e}",
                uri(path)
            ),
        )
    })? {
        let gzi = GZIIndex::resolveIndexNameForBgzipFile(path);
        if !gzi.exists() {
            return Err(Failure(2, format!(
                "Fasta bgzip index file {} for reference {} does not exist. A gzi index can be created using bgzip.",
                uri(&gzi), uri(path)
            )));
        }
    }
    Ok(())
}

/// A borrowed view can be consumed immediately by ReferenceContext.
/// Only the public sequence API promises a new, independent byte array.
pub(crate) enum Window<'a> {
    Direct(ReferenceSequence),
    Cached(&'a ReferenceSequence, Cow<'a, [u8]>),
}

impl<'a> Window<'a> {
    pub(crate) fn bases(&self) -> &[u8] {
        match self {
            Self::Direct(sequence) => sequence.getBases(),
            Self::Cached(_, bases) => bases,
        }
    }

    pub(crate) fn into_bases(self) -> Cow<'a, [u8]> {
        match self {
            Self::Direct(sequence) => Cow::Owned(sequence.getBases().to_vec()),
            Self::Cached(_, bases) => bases,
        }
    }

    fn into_sequence(self) -> ReferenceSequence {
        match self {
            Self::Direct(sequence) => sequence,
            Self::Cached(seq, bases) => {
                ReferenceSequence::new(seq.getName(), seq.getContigIndex(), bases.into_owned())
            }
        }
    }
}

pub struct CachingIndexedFastaSequenceFile {
    cacheSize: i64,
    cacheMissBackup: i64,
    preserveCase: bool,
    preserveIUPAC: bool,
    cacheHits: i64,
    cacheMisses: i64,
    source: Box<dyn ReferenceSequenceFile>,
    cacheStart: i64,
    cacheStop: i64,
    cached: Option<ReferenceSequence>,
    // Set only for a fully normalized cache entry with the requested index.
    cachedContig: Option<String>,
}

impl CachingIndexedFastaSequenceFile {
    pub fn fromGATKPath(fasta: &crate::gatk_path::GATKPath<'_>) -> HtsResult<Self> {
        Self::new(fasta.toPath()?)
    }

    pub fn new(path: impl AsRef<Path>) -> HtsResult<Self> {
        Self::withPreservedBases(path, false)
    }

    pub fn withPreservedBases(path: impl AsRef<Path>, preserve: bool) -> HtsResult<Self> {
        Self::withCacheSize(path, DEFAULT_CACHE_SIZE, preserve, preserve)
    }

    pub fn withCacheSize(
        path: impl AsRef<Path>,
        cacheSize: i64,
        preserveCase: bool,
        preserveIUPAC: bool,
    ) -> HtsResult<Self> {
        let path = path.as_ref();
        checkFastaPath(path)?;
        if cacheSize <= 0 {
            return Err(Failure(3, format!(
                "java.lang.IllegalStateException: Cache size must be > 0 but was {cacheSize}"
            )));
        }
        let source = Fasta::getReferenceSequenceFile(path).map_err(|e| {
            let reason = if e.getClassName() == "java.lang.IllegalArgumentException" {
                "Could not read reference sequence.  The FASTA must have either a .fasta or .fa extension"
            } else {
                e.getMessage().unwrap_or(e.getClassName())
            };
            Failure(2, format!("Couldn't read file {}. Error was: {reason}", uri(path)))
        })?;
        if !source.isIndexed() {
            let name = uri(path);
            return Err(Failure(2, format!(
                "Couldn't read file {name}. Error was: Could not load {name} as an indexed fasta despite passing checks before loading."
            )));
        }
        if source.getSequenceDictionary().is_none() {
            return Err(Failure(
                2,
                "Missing sequence dictionary for indexed reference".into(),
            ));
        }
        Ok(Self {
            source,
            cacheSize,
            cacheMissBackup: (cacheSize / 1000).max(1),
            preserveCase,
            preserveIUPAC,
            cacheHits: 0,
            cacheMisses: 0,
            cacheStart: -1,
            cacheStop: -1,
            cached: None,
            cachedContig: None,
        })
    }

    pub fn getSequenceDictionary(
        &self,
    ) -> HtsResult<&ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary> {
        self.source.getSequenceDictionary().ok_or_else(|| {
            Failure(
                2,
                "Missing sequence dictionary for indexed reference".into(),
            )
        })
    }

    fn read(&mut self, contig: &str, start: i64, stop: i64) -> HtsResult<ReferenceSequence> {
        self.source
            .getSubsequenceAt(contig, start, stop)
            .map_err(|e| Failure(3, e.toString()))?
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))
    }

    pub fn getCacheSize(&self) -> i64 { self.cacheSize }
    pub fn getCacheHits(&self) -> i64 { self.cacheHits }
    pub fn getCacheMisses(&self) -> i64 { self.cacheMisses }
    pub fn isPreservingCase(&self) -> bool { self.preserveCase }
    pub fn isIndexed(&self) -> bool { true }

    pub fn calcEfficiency(&self) -> f64 {
        100.0 * self.cacheHits as f64 / (self.cacheMisses as f64 + self.cacheHits as f64 * 1.0)
    }

    pub fn printEfficiency(&self, priority: ruhtsjdk::htsjdk::samtools::util::LogLevel) {
        use crate::logging_utils::LoggingUtils;
        use ruhtsjdk::htsjdk::samtools::util::Log;
        use rupicard_jdk::java::util::formatter::DoubleFormat;
        use std::sync::LazyLock;
        if !Log::isEnabled(priority) {
            return;
        }
        static FORMAT: LazyLock<DoubleFormat<'static>> =
            LazyLock::new(|| DoubleFormat::parse("%.6f").expect("fixed efficiency format"));
        let rate = FORMAT.format(self.calcEfficiency()).expect("valid double format");
        LoggingUtils::logDuringParsing(priority, "CachingIndexedFastaSequenceFile", format_args!(
            "### CachingIndexedFastaReader: hits={} misses={} efficiency {rate}%",
            self.cacheHits, self.cacheMisses,
        ));
    }

    pub fn nextSequence(&mut self) -> HtsResult<Option<ReferenceSequence>> {
        self.source.nextSequence().map_err(|e| Failure(3, e.toString()))
    }

    /// Reset sequential iteration without clearing the random access cache.
    pub fn reset(&mut self) -> HtsResult<()> {
        self.source.reset().map_err(|e| Failure(3, e.toString()))
    }

    pub fn getSequence(&mut self, contig: &str) -> HtsResult<ReferenceSequence> {
        let length = self.getSequenceDictionary()?.getSequence(contig)
            .ok_or_else(|| Failure(3, format!(
                "java.lang.IllegalArgumentException: Contig: {contig} not found in sequence dictionary."
            )))?.getSequenceLength();
        self.getSubsequenceAt(contig, 1, i64::from(length))
    }

    fn normalize(
        sequence: &mut ReferenceSequence,
        skipFirst: bool,
        preserveCase: bool,
        preserveIUPAC: bool,
    ) -> HtsResult<()> {
        let bases = sequence.getBasesMut();
        if !preserveCase {
            StringUtil::toUpperCaseInPlace(bases);
        }
        if !preserveIUPAC {
            convertIUPACtoN(bases, true, skipFirst).map_err(|message| Failure(2, message))?;
        }
        Ok(())
    }

    fn fillCache(&mut self, contig: &str, index: i32, length: i32, start: i64) -> HtsResult<()> {
        self.cacheMisses = self.cacheMisses.wrapping_add(1);
        self.cachedContig = None;
        self.cacheStart = start.wrapping_sub(self.cacheMissBackup).max(0);
        self.cacheStop = start.wrapping_add(self.cacheSize)
            .wrapping_add(self.cacheMissBackup).min(i64::from(length));
        let sequence = self.read(contig, self.cacheStart, self.cacheStop)?;
        // The coordinate zero byte precedes the contig. Publish the fetched
        // sequence before base conversion, matching the Java failure path.
        let cached = self.cached.insert(sequence);
        Self::normalize(cached, self.cacheStart == 0, self.preserveCase, self.preserveIUPAC)?;
        if cached.getContigIndex() == index {
            self.cachedContig = Some(contig.to_owned());
        }
        Ok(())
    }

    #[inline]
    pub(crate) fn covers(&self, contig: &str, start: i64, stop: i64) -> bool {
        start >= self.cacheStart && stop <= self.cacheStop
            && self.cachedContig.as_deref() == Some(contig)
    }

    /// Fast path for an already validated, unclipped reference window.
    #[inline]
    pub(crate) fn cachedBase(
        &mut self, contig: &str, first: i64, last: i64, position: i32,
    ) -> Option<u8> {
        if last - first >= self.cacheSize || !self.covers(contig, first, last) {
            return None;
        }
        let bases = self.cached.as_ref()?.getBases();
        if last - self.cacheStart >= bases.len() as i64 {
            return None;
        }
        let base = *bases.get((i64::from(position) - self.cacheStart) as usize)?;
        self.cacheHits = self.cacheHits.wrapping_add(1);
        Some(base)
    }

    pub fn getSubsequenceAt(
        &mut self, contig: &str, start: i64, stop: i64,
    ) -> HtsResult<ReferenceSequence> {
        self.window(contig, start, stop, None).map(Window::into_sequence)
    }

    /// ReferenceContext may have already resolved the dictionary record
    /// while clipping to a contig. Do not repeat that lookup on a miss.
    pub(crate) fn window(
        &mut self,
        contig: &str,
        start: i64,
        stop: i64,
        record: Option<(i32, i32)>,
    ) -> HtsResult<Window<'_>> {
        if stop.wrapping_sub(start).wrapping_add(1) > self.cacheSize {
            self.cacheMisses = self.cacheMisses.wrapping_add(1);
            let mut result = self.read(contig, start, stop)?;
            Self::normalize(&mut result, start < 1, self.preserveCase, self.preserveIUPAC)?;
            return Ok(Window::Direct(result));
        }

        let mut hit = self.covers(contig, start, stop);
        if !hit {
            let (index, length) = match record {
                Some(pair) => pair,
                None => {
                    let dictionary = self.getSequenceDictionary()?;
                    let info = dictionary.getSequence(contig).ok_or_else(|| {
                        let names = dictionary.getSequences().iter()
                            .map(|s| s.getSequenceName().unwrap_or_default()).collect::<Vec<_>>();
                        Failure(2, format!(
                            "Contig {contig} not present in the sequence dictionary [{}]\n",
                            names.join(", ")
                        ))
                    })?;
                    (info.getSequenceIndex(), info.getSequenceLength())
                }
            };
            if stop > i64::from(length) {
                let message = format!(
                    "Query asks for data past end of contig. Query contig {contig} start:{start} stop:{stop} contigLength:{length}"
                );
                return Err(crate::queryname_sam::exception("htsjdk.samtools.SAMException", message));
            }
            // An alternate name can still refer to the same dictionary index.
            hit = start >= self.cacheStart && stop <= self.cacheStop
                && self.cached.as_ref().is_some_and(|s| s.getContigIndex() == index);
            if !hit {
                self.fillCache(contig, index, length, start)?;
            }
        }
        if hit {
            self.cacheHits = self.cacheHits.wrapping_add(1);
        }

        let sequence = self.cached.as_ref().expect("reference cache populated");
        let first = start.wrapping_sub(self.cacheStart) as i32;
        let last = stop.wrapping_sub(start).wrapping_add(i64::from(first)).wrapping_add(1) as i32;
        let len = last.wrapping_sub(first);
        if len < 0 {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: {first} > {last}")));
        }
        if first < 0 || first > sequence.length() {
            return Err(Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: BUG: bad array indexing.  Cache start {} and end {}, request start {start} end {stop}, offset start {first} and end {last}, base size {}",
                self.cacheStart, self.cacheStop, sequence.length()
            )));
        }
        let tail = &sequence.getBases()[first as usize..];
        let bases = match tail.get(..len as usize) {
            Some(bytes) => Cow::Borrowed(bytes),
            None => {
                // Arrays.copyOfRange pads a short source with zero bytes.
                let mut padded = vec![0; len as usize];
                padded[..tail.len()].copy_from_slice(tail);
                Cow::Owned(padded)
            }
        };
        Ok(Window::Cached(sequence, bases))
    }

    /// A ReferenceWalker with the default single-base window can consume
    /// consecutive cache hits together. Fetch from the first missing locus
    /// only, preserving the original read-ahead and IUPAC validation bounds.
    pub(crate) fn sequentialBases(
        &mut self,
        contig: &str,
        start: i64,
        stop: i64,
    ) -> HtsResult<&[u8]> {
        if start < 1 || stop < start {
            return Err(Failure(
                3,
                format!("Invalid reference interval {contig}:{start}-{stop}"),
            ));
        }
        if start < self.cacheStart
            || start > self.cacheStop
            || self.cachedContig.as_deref() != Some(contig)
        {
            let record = self
                .getSequenceDictionary()?
                .getSequence(contig)
                .ok_or_else(|| {
                    Failure(
                        2,
                        format!(
                    "Given reference file does not have data at the requested contig({contig})!"
                ),
                    )
                })?;
            let index = record.getSequenceIndex();
            let length = record.getSequenceLength();
            self.fillCache(contig, index, length, start)?;
        } else {
            self.cacheHits = self.cacheHits.wrapping_add(1);
        }
        let from = (start - self.cacheStart) as usize;
        let to = (stop.min(self.cacheStop) - self.cacheStart + 1) as usize;
        self.cached
            .as_ref()
            .and_then(|seq| seq.getBases().get(from..to))
            .filter(|bases| !bases.is_empty())
            .ok_or_else(|| {
                Failure(
                    3,
                    format!("Invalid reference cache for {contig}:{start}-{stop}"),
                )
            })
    }

    /// Start a fresh task on the same indexed FASTA. Never let a window
    /// loaded for an earlier partition suppress fetching and validating
    /// the first full window of the new partition.
    pub(crate) fn resetWindow(&mut self) {
        self.cacheStart = -1;
        self.cacheStop = -1;
        self.cacheHits = 0;
        self.cacheMisses = 0;
        self.cached = None;
        self.cachedContig = None;
    }

    pub fn close(mut self) -> HtsResult<()> {
        self.source.close().map_err(|_| {
            Failure(
                3,
                format!(
            "org.broadinstitute.hellbender.exceptions.GATKException: Error closing file: {}",
            self.source.toString()
        ),
            )
        })
    }
}

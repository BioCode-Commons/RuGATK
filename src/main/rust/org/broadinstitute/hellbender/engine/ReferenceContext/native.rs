//! Indexed local reference for GenotypeGVCFs and ReferenceWalker.
//! One reader and FASTA cache live for the traversal. Each call supplies the
//! actual interval of its ReferenceContext, including overlapping variants.
#![allow(non_snake_case)]

use crate::{
    base_utils::convertIUPACtoN,
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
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

const WINDOW: i32 = 10;
const DEFAULT_CACHE_SIZE: i64 = 1_000_000;
const CACHE_MISS_BACKUP: i64 = DEFAULT_CACHE_SIZE / 1_000;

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

pub struct ReferenceContext {
    source: Box<dyn ReferenceSequenceFile>,
    cacheStart: i64,
    cacheStop: i64,
    cached: Option<ReferenceSequence>,
    // Set only for a fully normalized cache entry with the requested index.
    cachedContig: Option<String>,
}

impl ReferenceContext {
    /// Open a validated path with the same error classification for raw and cached reads.
    pub(crate) fn openIndexedSource(path: &Path) -> HtsResult<Box<dyn ReferenceSequenceFile>> {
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
        Ok(source)
    }

    pub fn new(path: impl AsRef<Path>) -> HtsResult<Self> {
        let path = path.as_ref();
        checkFastaPath(path)?;
        let source = Self::openIndexedSource(path)?;
        if source.getSequenceDictionary().is_none() {
            return Err(Failure(
                2,
                "Missing sequence dictionary for indexed reference".into(),
            ));
        }
        Ok(Self {
            source,
            cacheStart: 0,
            cacheStop: 0,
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

    fn normalize(sequence: &mut ReferenceSequence, skipFirst: bool) -> HtsResult<()> {
        let bases = sequence.getBasesMut();
        StringUtil::toUpperCaseInPlace(bases);
        convertIUPACtoN(bases, true, skipFirst).map_err(|message| Failure(2, message))?;
        Ok(())
    }

    fn fillCache(
        &mut self,
        contig: &str,
        contigIndex: i32,
        length: i32,
        first: i64,
    ) -> HtsResult<()> {
        self.cachedContig = None;
        self.cacheStart = (first - CACHE_MISS_BACKUP).max(0);
        self.cacheStop = (first + DEFAULT_CACHE_SIZE + CACHE_MISS_BACKUP).min(i64::from(length));
        let sequence = self.read(contig, self.cacheStart, self.cacheStop)?;
        // Coordinate zero includes the byte preceding the first base.
        // Install the cache before conversion, as in the Java reader.
        let cached = self.cached.insert(sequence);
        Self::normalize(cached, self.cacheStart == 0)?;
        if cached.getContigIndex() == contigIndex {
            self.cachedContig = Some(contig.to_owned());
        }
        Ok(())
    }

    /// A ReferenceWalker with the default single-base window can consume
    /// consecutive cache hits together. Fetch from the first missing locus
    /// only, preserving the original read-ahead and IUPAC validation bounds.
    #[cfg(feature = "jvm-free")]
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
            self.fillCache(
                contig,
                record.getSequenceIndex(),
                record.getSequenceLength(),
                start,
            )?;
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

    /// ReferenceContext.getBases(SimpleInterval). Clip the requested interval
    /// to the contig and use the same full-interval cache policy as the Java
    /// reader. Borrow cached bases until the next query instead of copying.
    #[cfg(feature = "jvm-free")]
    pub(crate) fn getBases(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> HtsResult<std::borrow::Cow<'_, [u8]>> {
        self.basesForWindow::<true>(contig, start, end)
    }

    /// Consume one complete dictionary contig before dropping the HTSJDK
    /// ReferenceSequence. Large windows bypass the cache as in getBases,
    /// without copying every base into an intermediate owned byte array.
    #[cfg(feature = "jvm-free")]
    pub(crate) fn withContigBases<T>(
        &mut self,
        contig: &str,
        length: i32,
        consume: impl FnOnce(&[u8]) -> HtsResult<T>,
    ) -> HtsResult<T> {
        if i64::from(length) > DEFAULT_CACHE_SIZE
            && self.getSequenceDictionary()?.getSequence(contig)
                .is_some_and(|seq| seq.getSequenceLength() == length)
        {
            let mut sequence = self.read(contig, 1, i64::from(length))?;
            Self::normalize(&mut sequence, false)?;
            consume(sequence.getBases())
        } else {
            consume(&self.getBases(contig, 1, length)?)
        }
    }

    /// ReferenceContext.getBases() uses its existing window directly. It
    /// must not trim a window that extends beyond the reference contig.
    #[cfg(feature = "jvm-free")]
    pub(crate) fn getWindowBases(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> HtsResult<std::borrow::Cow<'_, [u8]>> {
        self.basesForWindow::<false>(contig, start, end)
    }

    #[cfg(feature = "jvm-free")]
    fn basesForWindow<const CLIP: bool>(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> HtsResult<std::borrow::Cow<'_, [u8]>> {
        let validate = |start, end| {
            SimpleInterval::validatePositions(Some(contig), start, end)
                .map_err(|e| Failure(3, e.to_string()))
        };
        validate(start, end)?;
        let first = i64::from(start);
        let mut last = i64::from(end);
        if first < self.cacheStart
            || last > self.cacheStop
            || self.cachedContig.as_deref() != Some(contig)
        {
            if !CLIP && last - first + 1 > DEFAULT_CACHE_SIZE {
                let mut direct = self.read(contig, first, last)?;
                Self::normalize(&mut direct, false)?;
                return Ok(std::borrow::Cow::Owned(direct.getBases().to_vec()));
            }
            let dictionary = self.getSequenceDictionary()?;
            let record = dictionary.getSequence(contig).ok_or_else(|| {
                if CLIP {
                    Failure(2, format!("Given reference file does not have data at the requested contig({contig})!"))
                } else {
                    let names = dictionary.getSequences().iter()
                        .map(|s| s.getSequenceName().unwrap_or_default()).collect::<Vec<_>>();
                    Failure(2, format!("Contig {contig} not present in the sequence dictionary [{}]\n", names.join(", ")))
                }
            })?;
            let length = record.getSequenceLength();
            if !CLIP && end > length {
                return Err(crate::queryname_sam::exception("htsjdk.samtools.SAMException",
                    format!("Query asks for data past end of contig. Query contig {contig} start:{start} stop:{end} contigLength:{length}")));
            }
            let index = record.getSequenceIndex();
            let stop = end.min(length);
            validate(start, stop)?;
            last = i64::from(stop);
            if last - first + 1 > DEFAULT_CACHE_SIZE {
                let mut direct = self.read(contig, first, last)?;
                Self::normalize(&mut direct, false)?;
                return Ok(std::borrow::Cow::Owned(direct.getBases().to_vec()));
            }
            if first < self.cacheStart
                || last > self.cacheStop
                || self
                    .cached
                    .as_ref()
                    .is_none_or(|seq| seq.getContigIndex() != index)
            {
                self.fillCache(contig, index, length, first)?;
            }
        }
        let from = (first - self.cacheStart) as usize;
        let to = (last - self.cacheStart + 1) as usize;
        let bases = self
            .cached
            .as_ref()
            .and_then(|seq| seq.getBases().get(from..to))
            .ok_or_else(|| {
                Failure(
                    3,
                    format!("Invalid reference cache for {contig}:{first}-{last}"),
                )
            })?;
        Ok(std::borrow::Cow::Borrowed(bases))
    }

    /// Group-by-locus traversal uses a one-base interval, even if several
    /// variants overlap the locus.
    pub fn getBase(&mut self, contig: &str, position: i32) -> HtsResult<u8> {
        self.getBaseForInterval(contig, position, position)
    }

    /// By-variant traversal uses both endpoints of the driving record.
    /// The window is clipped to the contig, independently of traversal -L.
    pub fn getBaseForInterval(&mut self, contig: &str, start: i32, end: i32) -> HtsResult<u8> {
        SimpleInterval::validatePositions(Some(contig), start, end)
            .map_err(|e| Failure(3, e.to_string()))?;
        // A complete window in the current cache needs neither another
        // dictionary lookup nor clipping. Use wide endpoints here so that
        // wrapped or truncated windows go through the original checks below.
        let first = (i64::from(start) - i64::from(WINDOW)).max(1);
        let last = i64::from(end) + i64::from(WINDOW);
        if first >= self.cacheStart
            && last <= self.cacheStop
            && last - first < DEFAULT_CACHE_SIZE
            && self.cachedContig.as_deref() == Some(contig)
        {
            if let Some(seq) = &self.cached {
                let bases = seq.getBases();
                if last - self.cacheStart < bases.len() as i64 {
                    return Ok(bases[(i64::from(start) - self.cacheStart) as usize]);
                }
            }
        }
        let record = self
            .source
            .getSequenceDictionary()
            .and_then(|d| d.getSequence(contig))
            .ok_or_else(|| {
                Failure(
                    2,
                    format!(
                "Given reference file does not have data at the requested contig({contig})!"
            ),
                )
            })?;
        let contigIndex = record.getSequenceIndex();
        let length = record.getSequenceLength();
        let first = start.wrapping_sub(WINDOW).max(1);
        let last = end.wrapping_add(WINDOW).min(length);
        SimpleInterval::validatePositions(Some(contig), first, last)
            .map_err(|e| Failure(3, e.to_string()))?;
        let offset = i64::from(start - first);
        let first = i64::from(first);
        let last = i64::from(last);
        let size = last - first + 1;

        // CachingIndexedFastaSequenceFile.getSubsequenceAt normalizes the
        // entire fetched range. Even an invalid byte after the queried base
        // must fail before getBase indexes the cropped window.
        let mut direct;
        let (sequence, base, windowSize) = if size > DEFAULT_CACHE_SIZE {
            direct = self.read(contig, first, last)?;
            Self::normalize(&mut direct, first < 1)?;
            (&direct, offset, i64::from(direct.length()))
        } else {
            if first < self.cacheStart
                || last > self.cacheStop
                || self
                    .cached
                    .as_ref()
                    .is_none_or(|seq| seq.getContigIndex() != contigIndex)
            {
                self.fillCache(contig, contigIndex, length, first)?;
            }
            let cached = self.cached.as_ref().expect("reference cache populated");
            let from = first - self.cacheStart;
            if from > i64::from(cached.length()) {
                return Err(Failure(3, format!(
                    "org.broadinstitute.hellbender.exceptions.GATKException: BUG: bad array indexing.  Cache start {} and end {}, request start {first} end {last}, offset start {from} and end {}, base size {}",
                    self.cacheStart, self.cacheStop, from + size, cached.length()
                )));
            }
            (cached, from + offset, size)
        };
        // The observable array length is that of the clipped window, even
        // though no copy of that subarray is needed for a single base.
        if offset >= windowSize {
            return Err(Failure(3, format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {offset} out of bounds for length {windowSize}"
            )));
        }
        // Arrays.copyOfRange zero-pads a tail past the source array. An
        // indexed reader returns an exact-length array on every successful read.
        Ok(sequence.getBases().get(base as usize).copied().unwrap_or(0))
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

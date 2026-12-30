//! Local feature readers and the shared indexed query cache.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_cache::FeatureCache,
    feature_input::FeatureInput,
    genomicsdb_export::GenomicsDBFeatureReader,
    genomicsdb_options::GenomicsDBOptions,
    simple_interval::SimpleInterval,
};
use std::{
    io::{self, Write},
    path::Path,
};

pub(crate) fn getGenomicsDBFeatureReader(
    workspace: &Path,
    options: GenomicsDBOptions<'_>,
) -> HtsResult<GenomicsDBFeatureReader> {
    if matches!(workspace.try_exists(), Ok(false)) {
        return Err(Failure(
            2,
            format!(
                "GenomicsDB workspace drivingVariantFile:gendb://{} does not exist",
                workspace.display()
            ),
        ));
    }
    GenomicsDBFeatureReader::new(workspace, options).map_err(|e| {
        if e.kind() == io::ErrorKind::Unsupported {
            Failure(69, e.to_string())
        } else {
            Failure(2, "Couldn't create GenomicsDBFeatureReader".to_owned())
        }
    })
}

pub(crate) fn getGenomicsDBVariantReader(
    workspace: &Path,
    options: GenomicsDBOptions<'_>,
) -> HtsResult<Box<dyn ruhtsjdk::htsjdk::variant::vcf::VCFReader>> {
    getGenomicsDBFeatureReader(workspace, options)?.intoVCFReader()
        .map_err(|error| Failure(3, error.to_string()))
}

/// Common queryAndPrefetch state for both indexed reader implementations.
/// Keep the original input name for errors and render the tag only for DEBUG.
struct QueryCache<F> {
    records: FeatureCache<F>,
    name: String,
    tag: Option<String>,
    logged: bool,
}

impl<F> QueryCache<F> {
    fn new(raw: &str, tag: Option<&str>) -> Self {
        Self {
            records: FeatureCache::new(),
            name: raw.to_owned(),
            tag: tag.map(str::to_owned),
            logged: false,
        }
    }

    /// A hit is ready to read. A miss returns the full window to refill.
    fn prepare(
        &mut self, indexed: bool, contig: &str, start: i32, end: i32, lookahead: i32,
    ) -> HtsResult<Option<SimpleInterval>>
    where
        F: crate::feature_cache::CacheRecord,
    {
        // Native callers pass the window per query instead of at construction.
        if lookahead < 0 {
            return Err(crate::queryname_sam::exception(
                "java.lang.IllegalArgumentException", "Query lookahead bases must be >= 0",
            ));
        }
        if !indexed {
            return Err(crate::variant_walker::native::user(format!(
                "Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile",
                self.name
            )));
        }
        if self.records.cacheHitBounds(Some(contig), start, end) {
            self.records.trimToNewStartPosition(start)?;
            return Ok(None);
        }
        let stop = end.checked_add(lookahead).ok_or_else(|| {
            crate::queryname_sam::exception("java.lang.ArithmeticException", "integer overflow")
        })?;
        SimpleInterval::new(Some(contig), start, stop)
            .map(Some)
            .map_err(|e| Failure(3, e.to_string()))
    }

    fn debugName(&self, includePath: bool) -> Option<String> {
        let input = FeatureInput::from_argument(&self.name, self.tag.as_deref()).ok()?;
        let value = if includePath { input.toString() } else { input.getName() };
        value.ok().flatten().map(|name| name.into_owned())
    }

    fn printCacheStats(&self) {
        if crate::command_line_program_native::debugEnabled() {
            self.records.printCacheStatisticsFor(
                self.debugName(false).as_deref().unwrap_or(&self.name)
            );
        }
    }

    fn logCacheOnClose(&mut self) {
        if self.logged { return; }
        self.logged = true;
        if crate::command_line_program_native::debugEnabled() {
            let _ = writeln!(
                io::stderr().lock(),
                "DEBUG FeatureDataSource - Cache statistics for FeatureInput {}:",
                self.debugName(true).as_deref().unwrap_or(&self.name)
            );
            self.records.printCacheStatistics();
        }
    }
}

// Callers may move the underlying reader out of the source. Tie the fallback
// close diagnostic to the cache, leaving ownership of the reader unchanged.
impl<F> Drop for QueryCache<F> {
    fn drop(&mut self) {
        self.logCacheOnClose();
    }
}

/// Indexed variant track for monotonically increasing single-locus queries.
/// Keep the original query span and first overlapping record in file order.
pub(crate) mod variant_track {
    use super::*;
    use crate::{required_interval_argument_collection::checkIndex, variant_walker::native::user};
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::SAMSequenceDictionary,
        variant::{variantcontext::VariantContext, vcf::{VCFFileReader, VCFReader}},
    };

    pub(crate) struct FeatureDataSource {
        pub(crate) reader: VCFFileReader,
        queryCache: QueryCache<VariantContext>,
        indexed: bool,
    }

    /// Header contigs take precedence. Look in the index only on a header
    /// miss, without modifying VCF metadata or reopening the variant file.
    pub(crate) fn dictionaryForVariants(
        header: Option<SAMSequenceDictionary>, indexed: Option<&HtsPath>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        if header.as_ref().is_some_and(|d| !d.isEmpty()) {
            return Ok(header);
        }
        if let Some(spec) = indexed {
            return crate::index_utils_native::createSequenceDictionaryFromFeatureIndex(
                spec.toPath().map_err(user)?, spec.getURIString(),
            );
        }
        Ok(None)
    }

    impl FeatureDataSource {
        const DEFAULT_QUERY_LOOKAHEAD_BASES: i32 = 1000;

        pub(crate) fn new(raw: &str, tag: Option<&str>) -> HtsResult<Self> {
            let spec = HtsPath::new(raw).map_err(user)?;
            let path = spec.toPath().map_err(user)?;
            if !path.try_exists().map_err(user)? {
                return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.", spec.getURIString())));
            }
            let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
            let indexed = reader.isQueryable().map_err(user)?;
            checkIndex(raw, tag, indexed)?;
            Ok(Self { reader, queryCache: QueryCache::new(raw, tag), indexed })
        }

        pub(crate) fn getSequenceDictionary(&self) -> HtsResult<Option<SAMSequenceDictionary>> {
            let header = self.reader.getFileHeader().getSequenceDictionary().map_err(user)?;
            let path = (self.indexed && header.as_ref().is_none_or(|d| d.isEmpty()))
                .then(|| HtsPath::new(&self.queryCache.name))
                .transpose()
                .map_err(user)?;
            dictionaryForVariants(header, path.as_ref())
        }

        pub(crate) fn firstOverlapping(&mut self, contig: &str, pos: i32) -> HtsResult<Option<&VariantContext>> {
            self.seek(contig, pos, pos, Self::DEFAULT_QUERY_LOOKAHEAD_BASES)?;
            Ok(self.queryCache.records.getCachedFeaturesUpToStopPosition(pos).next())
        }

        pub(crate) fn getValues(&mut self, contig: &str, pos: i32, stop: i32, queryLookaheadBases: i32)
            -> HtsResult<impl Iterator<Item = &VariantContext>>
        {
            self.seek(contig, pos, stop, queryLookaheadBases)?;
            Ok(self.queryCache.records.getCachedFeaturesUpToStopPosition(stop))
        }

        fn seek(&mut self, contig: &str, pos: i32, stop: i32, queryLookaheadBases: i32) -> HtsResult<()> {
            if let Some(interval) = self.queryCache.prepare(self.indexed, contig, pos, stop, queryLookaheadBases)? {
                let mut iter = self.reader.query(contig, pos, interval.getEnd()).map_err(user)?;
                let loaded = self.queryCache.records.tryFill(
                    iter.by_ref().map(|record| record.map_err(user)), interval,
                );
                iter.close();
                loaded?;
            }
            Ok(())
        }

        pub(crate) fn printCacheStats(&self) {
            self.queryCache.printCacheStats();
        }
    }
}

/// BED features are queried in the same one-based closed intervals as
/// variants. Keep only the bounds after decoding through the BED codec.
pub(crate) mod bed_track {
    use super::QueryCache;
    use crate::{
        failure::HtsResult, gatk_tool_native::sequences,
        index_utils_native::createSequenceDictionaryFromFeatureIndex,
        required_interval_argument_collection::checkIndex,
        sequence_dictionary_utils::validateDictionaries,
        variant_walker::native::user,
    };
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::{util::Locatable, SAMSequenceDictionary},
        tribble::{bed::{BEDCodec, FullBEDFeature}, AbstractFeatureReader, FeatureReader},
    };

    pub(crate) struct FeatureDataSource {
        reader: Box<dyn FeatureReader<Record = FullBEDFeature, Header = ()>>,
        queryCache: QueryCache<(i32, i32)>,
        indexed: bool,
    }

    impl FeatureDataSource {
        pub(crate) fn new(raw: &str, tag: Option<&str>) -> HtsResult<Self> {
            let spec = HtsPath::new(raw).map_err(user)?;
            if !spec.toPath().map_err(user)?.try_exists().map_err(user)? {
                return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.",
                    spec.getURIString())));
            }
            let mut reader = AbstractFeatureReader::getFeatureReaderWithRequirement(
                raw, BEDCodec::new(), false,
            ).map_err(user)?;
            let indexed = reader.hasIndex().map_err(user)?;
            checkIndex(raw, tag, indexed)?;
            Ok(Self { reader, indexed, queryCache: QueryCache::new(raw, tag) })
        }

        pub(crate) fn validate(&self, dictionary: Option<&SAMSequenceDictionary>) -> HtsResult<()> {
            if !self.indexed { return Ok(()); }
            let spec = HtsPath::new(&self.queryCache.name).map_err(user)?;
            let indexed = createSequenceDictionaryFromFeatureIndex(
                spec.toPath().map_err(user)?, spec.getURIString(),
            )?;
            if let (Some(best), Some(track)) = (dictionary, indexed) {
                validateDictionaries("best available", &sequences(best)?, "features",
                    &sequences(&track)?, false)?;
            }
            Ok(())
        }

        pub(crate) fn hasValues(
            &mut self, contig: &str, start: i32, end: i32, lookahead: i32,
        ) -> HtsResult<bool> {
            if let Some(interval) = self.queryCache.prepare(self.indexed, contig, start, end, lookahead)? {
                let mut iter = self.reader.query(contig, start, interval.getEnd()).map_err(user)?;
                let loaded = self.queryCache.records.tryFill(
                    iter.by_ref().map(|feature| feature.map(|f| (f.getStart(), f.getEnd())).map_err(user)),
                    interval,
                );
                iter.close();
                loaded?;
            }
            Ok(self.queryCache.records.getCachedFeaturesUpToStopPosition(end).next().is_some())
        }

        pub(crate) fn printCacheStats(&self) {
            self.queryCache.printCacheStats();
        }

        pub(crate) fn close(&mut self) -> HtsResult<()> {
            self.queryCache.logCacheOnClose();
            self.reader.close().map_err(user)
        }
    }
}

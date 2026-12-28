//! Query feature coordinates for the current read, including overlapping sites
//! that begin before the read. Keep feature source order for multi-track input.
#![allow(non_snake_case)]
use crate::{
    auto_closeable_collection::AutoCloseableCollection,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::dictionaryForVariants,
    feature_manager_native::{getCodecForFile, Codec},
    gatk_tool_native::sequences,
    queryname_sam::{exception, sam_error},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::checkIndex,
    sequence_dictionary_utils::validateDictionaries,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::{IOUtil, Locatable}, SAMFileHeader, SAMRecord},
    tribble::{bed::FullBEDFeature, AbstractFeatureReader, CloseableTribbleIterator, Feature, FeatureReader},
    variant::vcf::{VCFFileReader, VCFReader},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

enum Reader {
    Vcf(VCFFileReader),
    Bed(Box<dyn FeatureReader<Record = FullBEDFeature, Header = ()>>),
    Unindexed { path: String, spark: bool },
}
struct Source {
    reader: Reader,
    contig: String,
    left: i32,
    right: i32,
    // Prefix maxima allow binary search even for nested features.
    spans: Vec<(i32, i32, i32)>,
}
#[doc = include!("../DoNotSubclass.rs")]
/// This concrete Rust type keeps its sources and query cache private.
pub(crate) struct FeatureContext {
    sources: Vec<Source>,
    // Only present when more than one argument names the same source.
    sourceOrder: Option<Vec<usize>>,
    hits: Vec<(i32, i32)>,
    lookahead: i32,
}
impl Source {
    fn close(self) -> HtsResult<()> {
        match self.reader {
            Reader::Vcf(mut r) => r.close().map_err(user)?,
            Reader::Bed(mut r) => r.close().map_err(user)?,
            Reader::Unindexed { .. } => (),
        }
        Ok(())
    }
}
impl FeatureContext {
    // FeatureDataSource.refillQueryCache closes the per-interval cursor even
    // when decoding the next feature failed during lookahead.
    fn consumeQuery<T: Feature>(
        mut query: Box<dyn CloseableTribbleIterator<T> + '_>,
        mut add: impl FnMut(T),
    ) -> HtsResult<()> {
        let status = query.by_ref().try_for_each(|record| record.map(&mut add).map_err(user));
        query.close();
        status
    }

    fn new(
        readers: impl IntoIterator<Item = Reader>, lookahead: i32, sourceOrder: Option<Vec<usize>>,
    ) -> Self {
        Self {
            sources: readers
                .into_iter()
                .map(|reader| Source {
                    reader,
                    contig: String::new(),
                    left: 0,
                    right: 0,
                    spans: Vec::new(),
                })
                .collect(),
            sourceOrder,
            hits: Vec::new(),
            lookahead,
        }
    }
    pub(crate) fn withVariants(readers: Vec<VCFFileReader>, lookahead: i32) -> Self {
        Self::new(readers.into_iter().map(Reader::Vcf), lookahead, None)
    }

    // FeatureManager resolves a repeated FeatureInput to one source, while
    // FeatureContext.getValues(Collection) emits its hits on every occurrence.
    // Only share exact path/tag matches. Distinct URIs and tags stay separate.
    fn openKnownSites<T>(
        paths: &[String], tags: &[Option<String>],
        mut open: impl FnMut(&str, Option<&str>) -> HtsResult<T>,
    ) -> HtsResult<(Vec<T>, Option<Vec<usize>>)> {
        let mut readers = Vec::new();
        let mut order = None;
        let mut sources = std::collections::HashMap::new();
        for (i, path) in paths.iter().enumerate() {
            let tag = tags.get(i).and_then(Option::as_deref);
            let next = readers.len();
            let source = if paths.len() == 1 {
                next
            } else {
                *sources.entry((path.as_str(), tag)).or_insert(next)
            };
            if source == next {
                readers.push(open(path, tag)?);
            } else if order.is_none() {
                order = Some((0..next).collect::<Vec<_>>());
            }
            if let Some(order) = &mut order {
                order.push(source);
            }
        }
        Ok((readers, order))
    }

    pub(crate) fn withKnownVariants(
        paths: &[String], lookahead: i32, mut open: impl FnMut(&str) -> HtsResult<(VCFFileReader, bool)>,
    ) -> HtsResult<Self> {
        let (readers, order) = Self::openKnownSites(paths, &[], |path, _| {
            let (mut reader, localizedIndex) = open(path)?;
            let indexed = localizedIndex && reader.isQueryable().map_err(user)?;
            // As in forReads, fail in source order only on the first valid
            // interval query. An empty training partition never reaches it.
            if !indexed {
                let input = HtsPath::new(path).map_err(user)?;
                let local = input.toPath().map_err(user)?.to_string_lossy();
                if path.ends_with(".vcf.gz") {
                    // The Spark FeatureDataSource constructor passes the same
                    // path as the feature tag and the path to FeatureInput.
                    return Err(exception(
                        "org.broadinstitute.hellbender.exceptions.UserException$MissingIndex",
                        format!("An index is required but was not found for file {local}:{local}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input."),
                    ));
                }
                Ok(Reader::Unindexed { path: local.into_owned(), spark: true })
            } else {
                Ok(Reader::Vcf(reader))
            }
        })?;
        Ok(Self::new(readers, lookahead, order))
    }
    pub(crate) fn forReads(
        args: &ParsedArguments,
        header: &SAMFileHeader,
        reference: &ReferenceContext,
    ) -> HtsResult<Self> {
        // ReadWalker.FEATURE_CACHE_LOOKAHEAD, independent of the Spark join.
        const FEATURE_CACHE_LOOKAHEAD: i32 = 1_000;
        let validate = args.get("disable-sequence-dictionary-validation") != Some("true");
        let open = |raw: &str, tag: Option<&str>| {
            let spec = HtsPath::new(raw).map_err(user)?;
            let path = spec.toPath().map_err(user)?;
            // IOUtils.assertFileIsReadable(Path) precedes codec selection.
            let issue = match path.metadata() {
                Err(_) => Some("It doesn't exist."),
                Ok(info) if !info.is_file() => Some("It isn't a regular file"),
                Ok(_) if IOUtil::assertFileIsReadable(path).is_err() =>
                    Some("It is not readable, check the file permissions"),
                Ok(_) => None,
            };
            if let Some(issue) = issue {
                let absolute = HtsPath::new(&path.to_string_lossy()).map_err(user)?;
                return Err(user(format!(
                    "Couldn't read file {}. Error was: {issue}",
                    absolute.getURIString()
                )));
            }
            let (indexed, reader) = match getCodecForFile(spec.getURIString())? {
                Codec::Vcf(_) | Codec::Vcf3(_) | Codec::Bcf(_) => {
                    let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
                    let indexed = reader.isQueryable().map_err(user)?;
                    checkIndex(raw, tag, indexed)?;
                    (indexed, Reader::Vcf(reader))
                }
                Codec::Bed(codec) => {
                    let mut reader =
                        AbstractFeatureReader::getFeatureReaderWithRequirement(raw, codec, false)
                            .map_err(user)?;
                    let indexed = reader.hasIndex().map_err(user)?;
                    checkIndex(raw, tag, indexed)?;
                    (indexed, Reader::Bed(reader))
                }
                _ => {
                    return Err(Failure(
                        69,
                        "Native known sites currently require indexed VCF, BCF, or BED.".into(),
                    ))
                }
            };
            Ok((spec, indexed, reader))
        };
        let (readers, order) = Self::openKnownSites(
            args.values("known-sites"), args.tags("known-sites"), open,
        )?;
        // FeatureManager opens all inputs before GATKTool checks dictionaries.
        // A BED track has no VCF header, so only its index can supply names.
        if validate {
            let mut dictionaries = Vec::new();
            for (spec, indexed, reader) in &readers {
                let contigs = match reader {
                    Reader::Vcf(vcf) => vcf.getFileHeader().getSequenceDictionary().map_err(user)?,
                    _ => None,
                };
                if let Some(dict) = dictionaryForVariants(contigs, indexed.then_some(spec))? {
                    dictionaries.push(dict);
                }
            }
            if !dictionaries.is_empty() {
                let reference = sequences(reference.getSequenceDictionary()?)?;
                let reads = sequences(header.getSequenceDictionary())?;
                for dict in dictionaries {
                    let features = sequences(&dict)?;
                    validateDictionaries("reference", &reference, "features", &features, false)?;
                    validateDictionaries("reads", &reads, "features", &features, false)?;
                }
            }
        }
        let readers = readers.into_iter().map(|(spec, indexed, reader)| {
            if indexed { reader } else {
                Reader::Unindexed { path: spec.getRawInputString().to_owned(), spark: false }
            }
        });
        Ok(Self::new(readers, FEATURE_CACHE_LOOKAHEAD, order))
    }

    /// IntervalWalker initializes only variant sources with zero lookahead.
    /// Keep complete records in source order for FeatureContext.getValues.
    pub(crate) fn variantsForInterval(
        &mut self,
        interval: &crate::simple_interval::SimpleInterval,
    ) -> HtsResult<Vec<ruhtsjdk::htsjdk::variant::variantcontext::VariantContext>> {
        let mut values = Vec::new();
        for src in &mut self.sources {
            let Reader::Vcf(reader) = &mut src.reader else {
                return Err(Failure(69, "IntervalWalker requires indexed variant sources".into()));
            };
            let query = reader
                .query(interval.getContig(), interval.getStart(), interval.getEnd())
                .map_err(user)?;
            Self::consumeQuery(query, |record| values.push(record))?;
        }
        Ok(values)
    }

    pub(crate) fn getValues(&mut self, read: &SAMRecord) -> HtsResult<&[(i32, i32)]> {
        let contig = read.getReferenceName();
        let left = read.getAlignmentStart();
        self.hits.clear();
        if contig == "*" || left < 1 {
            return Ok(&[]);
        }
        let right = read.getAlignmentEnd().map_err(sam_error)?;
        if right < left {
            return Ok(&[]);
        }
        let mut appendHits = |src: &mut Source| -> HtsResult<()> {
            if src.contig != contig || left < src.left || right > src.right {
                if let Reader::Unindexed { path, spark } = &src.reader {
                    let message = format!("Input {path} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile");
                    // A query in JoinReadsWithVariants fails in a Spark task,
                    // not in the driver's argument or input validation.
                    return Err(if *spark {
                        exception("org.broadinstitute.hellbender.exceptions.UserException", message)
                    } else {
                        user(message)
                    });
                }
                let stop = right.checked_add(self.lookahead)
                    .ok_or_else(|| exception("java.lang.ArithmeticException", "integer overflow"))?;
                src.spans.clear();
                src.contig.clear();
                src.contig.push_str(contig);
                src.right = stop;
                let mut maximum = 0;
                let mut add = |start: i32, end: i32| {
                    maximum = maximum.max(end);
                    src.spans.push((start, end, maximum));
                };
                match &mut src.reader {
                    Reader::Vcf(reader) => Self::consumeQuery(
                        reader.query(contig, left, stop).map_err(user)?,
                        |record| add(record.getStart(), record.getEnd()),
                    )?,
                    Reader::Bed(reader) => Self::consumeQuery(
                        reader.query(contig, left, stop).map_err(user)?,
                        |record| add(record.getStart(), record.getEnd()),
                    )?,
                    Reader::Unindexed { .. } => unreachable!("checked before extending the query"),
                }
            }
            // FeatureCache.trimToNewStartPosition moves the lower bound on a
            // hit too. A subsequent backward query must refill the cache.
            src.left = left;
            let first = src.spans.partition_point(|s| s.2 < left);
            for &(start, end, _) in &src.spans[first..] {
                if start > right {
                    break;
                }
                if end >= left {
                    self.hits.push((start, end));
                }
            }
            Ok(())
        };
        if let Some(order) = &self.sourceOrder {
            for &i in order {
                appendHits(&mut self.sources[i])?;
            }
        } else {
            self.sources.iter_mut().try_for_each(appendHits)?;
        }
        Ok(&self.hits)
    }
    pub(crate) fn close(self) -> HtsResult<()> {
        for source in self.sources {
            source.close()?;
        }
        Ok(())
    }

    pub(crate) fn closeCollection(self) -> HtsResult<()> {
        AutoCloseableCollection::new(self.sources).close(Source::close)
    }
}

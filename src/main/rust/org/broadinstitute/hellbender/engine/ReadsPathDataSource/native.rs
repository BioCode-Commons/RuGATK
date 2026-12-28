//! ReadsPathDataSource.java — local SAM, BAM and CRAM input for native ReadWalker tools.
#![allow(non_snake_case)]
use super::{bad_record, input_error, open_source_with_stringency, traverse, Predicate, ReadArguments};
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        FactorySamReader, MergingSamRecordIterator, QueryInterval, SAMFileHeader, SAMRecord,
        SAMSequenceDictionary, SamFileHeaderMerger, SamReadIterator, SamReader,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{path::Path, sync::Arc};

#[path = "../../utils/iterators/SamReaderQueryingIterator/native.rs"]
mod querying;
use querying::SamReaderQueryingIterator;

/// The common per-input check runs after all index paths have been resolved
/// and counted, before the reader can reject a null validation policy.
pub(crate) fn assertReadable(path: &Path) -> HtsResult<()> {
    ruhtsjdk::htsjdk::samtools::util::IOUtil::assertFileIsReadable(path).map_err(|e| {
        input_error(format!(
            "Couldn't read file. Error was: {} with exception: {e}",
            path.display()
        ))
    })
}

// ReadsPathDataSource.getIntervalsOverlappingReader and
// SamReaderQueryingIterator.prepareQueryIntervals. A given sequence index
// may represent entirely different contigs in two inputs.
fn getIntervalsOverlappingReader(
    merged: &SAMSequenceDictionary,
    local: &SAMSequenceDictionary,
    regions: &[QueryInterval],
) -> HtsResult<Vec<QueryInterval>> {
    let mut selected = Vec::with_capacity(regions.len());
    for region in regions {
        let name = merged
            .getSequenceByIndex(region.referenceIndex)
            .and_then(|seq| seq.getSequenceName())
            .ok_or_else(|| input_error("Missing sequence name"))?;
        if let Some(seq) = local.getSequence(name) {
            if region.end <= seq.getSequenceLength() {
                selected.push(
                    QueryInterval::new(seq.getSequenceIndex(), region.start, region.end)
                        .map_err(input_error)?,
                );
            }
        }
    }
    Ok(QueryInterval::optimizeIntervals(&mut selected))
}

/// Use the same per-reader index errors and mapping into the local
/// sequence dictionary for ordinary walkers and assembly shards.
fn readerIterator<'r>(
    reader: &'r mut FactorySamReader<'static>,
    index: Option<&String>,
    regions: &[QueryInterval],
    unmapped_pass: bool,
    merged: Option<&SAMSequenceDictionary>,
    source_header: &SAMFileHeader,
) -> HtsResult<Option<SamReadIterator<'r>>> {
    let query_error = |e: ruhtsjdk::htsjdk::samtools::SamReaderError| {
        // BAMFileReader.getIndexType checks the suffix before file I/O.
        if e.className() == "htsjdk.samtools.SAMFormatException" {
            return crate::queryname_sam::reader_error(e);
        }
        if let Some(index) = index {
            if !index.contains("://") && !Path::new(index).exists() {
                return bad_record(format!(
                    "htsjdk.samtools.util.RuntimeIOException: {index}"
                ));
            }
        }
        bad_record(e)
    };
    let records = if unmapped_pass {
        reader.queryUnmapped().map_err(query_error)?
    } else if regions.is_empty() {
        reader.iterator().map_err(bad_record)?
    } else if let Some(dict) = merged {
        let local = getIntervalsOverlappingReader(
            dict,
            source_header.getSequenceDictionary(),
            regions,
        )?;
        if local.is_empty() {
            return Ok(None);
        }
        reader.query(&local, false).map_err(query_error)?
    } else {
        reader.query(regions, false).map_err(query_error)?
    };
    Ok(Some(records))
}

enum ShardReads<'r> {
    Single(SamReaderQueryingIterator<'r>),
    Merged(MergingSamRecordIterator<'r>),
    Empty,
}

impl Iterator for ShardReads<'_> {
    type Item = HtsResult<SAMRecord>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Single(stream) => stream.next().map(|r| r.map_err(bad_record)),
            Self::Merged(stream) => stream.next().map(|r| r.map_err(bad_record)),
            Self::Empty => None,
        }
    }
}

pub(crate) struct ReadsPathDataSource<'a> {
    sources: Vec<HtsPath>,
    indices: &'a [String],
    readers: Vec<FactorySamReader<'static>>,
    headers: Vec<Arc<SAMFileHeader>>,
    merger: Option<SamFileHeaderMerger>,
    pub(crate) has_cram: bool,
}

type OpenedReaders = (
    Vec<FactorySamReader<'static>>, Vec<Arc<SAMFileHeader>>, Option<SamFileHeaderMerger>,
);

impl<'a> ReadsPathDataSource<'a> {
    pub(crate) fn new(args: &'a ParsedArguments<'_>, ref_path: Option<&Path>) -> HtsResult<Self> {
        Self::newWithIndexCaching(args, ref_path, args.get("disable-bam-index-caching") != Some("true"))
    }

    pub(crate) fn newWithIndexCaching(
        args: &'a ParsedArguments<'_>,
        ref_path: Option<&Path>,
        cache_index: bool,
    ) -> HtsResult<Self> {
        Self::newWithStringency(args, ref_path, cache_index,
            Some(args.get("read-validation-stringency").unwrap_or("SILENT")))
    }

    pub(crate) fn newWithStringency(
        args: &'a ParsedArguments<'_>,
        ref_path: Option<&Path>,
        cache_index: bool,
        stringency: Option<&str>,
    ) -> HtsResult<Self> {
        Self::newWithReadIndices(args, ref_path, cache_index, stringency, args.values("read-index"))
    }

    pub(crate) fn newWithReadIndices(
        args: &'a ParsedArguments<'_>,
        ref_path: Option<&Path>,
        cache_index: bool,
        stringency: Option<&str>,
        indices: &'a [String],
    ) -> HtsResult<Self> {
        let inputs = args.values("input");
        let sources = inputs
            .iter()
            .map(|input| HtsPath::new(input).map_err(input_error))
            .collect::<HtsResult<Vec<_>>>()?;
        let has_cram = sources.iter().any(IOPath::isCram);
        Self::checkReference(has_cram, ref_path)?;
        let inputs = sources.iter().enumerate().map(|(i, source)| {
            (source, ReadArguments::Raw { index: indices.get(i).map(String::as_str), stringency })
        });
        let (readers, headers, merger) = Self::openReaders(
            inputs, indices.len(), ref_path, cache_index, args.get("verbosity") != Some("ERROR"),
        )?;
        Ok(Self { sources, indices, readers, headers, merger, has_cram })
    }

    /// GATKTool.initializeReads leaves the source absent for an empty
    /// optional list. When populated, resolve *all* input paths, then
    /// *all* explicit index paths, before checking counts and opening files.
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    pub(crate) fn fromOptionalInputs(
        args: &'a ParsedArguments<'_>, ref_path: Option<&Path>,
    ) -> HtsResult<Option<Self>> {
        use crate::{
            optional_read_input_argument_collection_native::OptionalReadInputArgumentCollection,
            read_input_argument_collection_native::ReadInputArgumentCollection,
        };
        let bound = OptionalReadInputArgumentCollection::new(args)?;
        let sources = bound.getReadPathSpecifiers();
        if sources.is_empty() { return Ok(None); }
        let has_cram = sources.iter().any(|s| s.path.isCram());
        Self::checkReference(has_cram, ref_path)?;
        let paths = bound.getReadPaths()?;
        let indices = bound.getReadIndexPaths()?.unwrap_or_default();
        let stringency = bound.getReadValidationStringency();
        let inputs = sources.iter().zip(paths).enumerate().map(|(i, (source, path))| {
            (&source.path, ReadArguments::Bound { path, index: indices.get(i).copied(), stringency })
        });
        let bounded = !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
        let (readers, headers, merger) = Self::openReaders(
            inputs, indices.len(), ref_path,
            bounded && args.get("disable-bam-index-caching") != Some("true"),
            args.get("verbosity") != Some("ERROR"),
        )?;
        // Preserve the original index strings only for later query diagnostics.
        Ok(Some(Self {
            sources: bound.intoSources(), indices: args.values("read-index"),
            readers, headers, merger, has_cram,
        }))
    }

    fn checkReference(has_cram: bool, ref_path: Option<&Path>) -> HtsResult<()> {
        if has_cram && ref_path.is_none() {
            return Err(input_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
        }
        Ok(())
    }

    fn openReaders<'s, 'v>(
        inputs: impl ExactSizeIterator<Item = (&'s HtsPath, ReadArguments<'v>)>,
        num_indices: usize, ref_path: Option<&Path>, cache_index: bool, warn_index_resolution: bool,
    ) -> HtsResult<OpenedReaders> {
        if num_indices != 0 && num_indices != inputs.len() {
            return Err(input_error(format!(
                "Must have the same number of BAM/CRAM/SAM paths and indices. Saw {} BAM/CRAM/SAMs but {} indices",
                inputs.len(), num_indices
            )));
        }
        let mut readers = Vec::with_capacity(inputs.len());
        let mut headers = Vec::with_capacity(inputs.len());
        for (source, binding) in inputs {
            let reader = open_source_with_stringency(
                source, binding, ref_path, cache_index, warn_index_resolution,
            )?;
            headers.push(
                reader
                    .getSharedFileHeader()
                    .ok_or_else(|| input_error("No BAM header"))?,
            );
            readers.push(reader);
        }
        if headers.is_empty() {
            return Err(input_error("No read headers"));
        }
        let merger = if headers.len() == 1 {
            None
        } else {
            Some(crate::gatk_tool_native::createHeaderMerger(
                headers.clone(),
            )?)
        };
        Ok((readers, headers, merger))
    }

    pub(crate) fn prepare_packed_bam_queries(&mut self) {
        for reader in &mut self.readers {
            reader.prepare_packed_bam_queries();
        }
    }

    pub(crate) fn prepare_sam_input(&mut self, args: &ParsedArguments<'_>) {
        if let ([reader], [input]) = (self.readers.as_mut_slice(), args.values("input")) {
            crate::queryname_sam::prepareSAMInput(reader, args, input, 1);
        }
    }

    pub(crate) fn getHeader(&self) -> &SAMFileHeader {
        self.merger
            .as_ref()
            .map_or(self.headers[0].as_ref(), |m| m.getMergedHeader())
    }

    #[cfg(feature = "jvm-free")]
    pub(crate) fn firstUnindexedSource(&self) -> Option<&HtsPath> {
        self.readers.iter().zip(&self.sources)
            .find_map(|(reader, source)| (!reader.hasIndex()).then_some(source))
    }

    pub(crate) fn setTraversalBounds(
        &self,
        regions: &[QueryInterval],
        unmapped: bool,
    ) -> HtsResult<()> {
        if !regions.is_empty() || unmapped {
            self.requireTraversalIndexes()?;
            if self.merger.is_some() && regions.is_empty() {
                return Err(Self::nullQueryIntervals());
            }
        }
        Ok(())
    }

    // setTraversalBounds checks indexes during startup. Conversion to
    // reader-specific contig indexes takes place later, in the iterator.
    pub(crate) fn requireTraversalIndexes(&self) -> HtsResult<()> {
        let mut missing = String::new();
        for (reader, source) in self.readers.iter().zip(&self.sources) {
            if !reader.hasIndex() {
                let path = source.toPath().map_err(input_error)?;
                let absolute = std::path::absolute(path).map_err(input_error)?;
                missing.push_str(&format!("\nsamtools index {}", absolute.display()));
            }
        }
        if !missing.is_empty() {
            return Err(input_error(format!(
                "Traversal by intervals was requested but some input files are not indexed.\nPlease index all input files:\n{missing}\n"
            )));
        }
        Ok(())
    }

    fn nullQueryIntervals() -> crate::failure::Failure {
        crate::queryname_sam::exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "java.util.List.stream()" because "queryIntervals" is null"#,
        )
    }

    /// ReadWalker may parse -L against a master or reference dictionary
    /// whose contig order differs from the BAM. Match by name before
    /// preparing the reader's optimized queries.
    pub(crate) fn traverseIntervals<T>(
        &mut self,
        intervals: &[crate::simple_interval::SimpleInterval],
        unmapped: bool,
        filters: &mut [Predicate<'_>],
        state: &mut T,
        apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    ) -> HtsResult<u64> {
        if intervals.is_empty() {
            if unmapped && self.merger.is_some() {
                // getIntervalsOverlappingReader calls queryIntervals.stream().
                return Err(Self::nullQueryIntervals());
            }
            return self.traverse_owned(&[], unmapped, filters, state, apply);
        }
        let dict = self.getHeader().getSequenceDictionary();
        let mut regions = Vec::with_capacity(intervals.len());
        for interval in intervals {
            let name = interval.getContig();
            let index = dict.getSequenceIndex(name);
            if index < 0 {
                if self.merger.is_some() {
                    // Multi-reader traversal filters each input by name and length.
                    continue;
                }
                return Err(input_error(format!(
                    "Contig {name} not present in reads sequence dictionary"
                )));
            }
            regions.push(QueryInterval::new(index, interval.getStart(), interval.getEnd())
                .map_err(input_error)?);
        }
        if self.merger.is_some() {
            // readerIterator optimizes only after filtering each reader's
            // intervals. An empty overlap must not trigger a whole-file scan.
            if regions.is_empty() && !unmapped {
                super::read_filter::ReadFilter::fromList(filters, dict)?;
                self.close()?;
                return Ok(0);
            }
        } else {
            regions = QueryInterval::optimizeIntervals(&mut regions);
        }
        self.traverse_owned(&regions, unmapped, filters, state, apply)
    }

    pub(crate) fn getSharedHeader(&self) -> Arc<SAMFileHeader> {
        match &self.merger {
            Some(merger) => merger.sharedHeader(),
            None => Arc::clone(&self.headers[0]),
        }
    }

    /// One overlap query for all the padded intervals of a local shard.
    /// The caller drops this iterator before the next shard borrows the readers.
    pub(crate) fn iteratorForShard<'r>(
        &'r mut self,
        regions: &[QueryInterval],
    ) -> HtsResult<impl Iterator<Item = HtsResult<SAMRecord>> + 'r + use<'a, 'r>> {
        self.setTraversalBounds(regions, false)?;
        let bounded = !regions.is_empty();
        let Self { readers, headers, indices, merger, .. } = self;
        if let Some(merger) = merger.as_ref() {
            let dictionary = merger.getMergedHeader().getSequenceDictionary();
            let mut streams = Vec::with_capacity(readers.len());
            for (i, (reader, header)) in readers.iter_mut().zip(headers.iter()).enumerate() {
                let Some(records) = readerIterator(
                    reader, indices.get(i), regions, false, Some(dictionary), header,
                )? else {
                    continue;
                };
                let records = if bounded {
                    SamReadIterator::new(
                        SamReaderQueryingIterator::new(records, true).map_err(bad_record)?,
                    )
                } else {
                    records
                };
                streams.push((Arc::clone(header), records));
            }
            if streams.is_empty() {
                return Ok(ShardReads::Empty);
            }
            let merged = if streams.len() > 1
                && merger.getMergedHeader().getSortOrder()
                    == ruhtsjdk::htsjdk::samtools::SortOrder::unsorted
            {
                // Initialization assigns a key to the first record of each nonempty
                // stream. A single such stream never compares identity keys. Avoid
                // consuming extra records to detect a JVM-dependent merge order.
                let count = std::rc::Rc::new(std::cell::Cell::new(0usize));
                let seen = std::rc::Rc::clone(&count);
                let merged = MergingSamRecordIterator::withIdentityHash(
                    merger, streams, true, move |_, ordinal, _| {
                        if ordinal == 0 {
                            seen.set(seen.get() + 1);
                        }
                        0
                    },
                ).map_err(bad_record)?;
                if count.get() > 1 {
                    return Err(crate::failure::Failure(
                        69, "HaplotypeCaller requires JVM-dependent ordering for overlapping unsorted read inputs".into(),
                    ));
                }
                merged
            } else {
                MergingSamRecordIterator::new(merger, streams, true).map_err(bad_record)?
            };
            return Ok(ShardReads::Merged(merged));
        }
        let records = readerIterator(
            &mut readers[0], indices.first(), regions, false, None, &headers[0],
        )?.expect("a single source uses the complete interval list");
        Ok(ShardReads::Single(
            SamReaderQueryingIterator::new(records, bounded).map_err(bad_record)?,
        ))
    }

    pub(crate) fn close(&mut self) -> HtsResult<()> {
        for reader in &mut self.readers {
            reader.close().map_err(bad_record)?;
        }
        Ok(())
    }

    // Consume the readers in a single pass. The merged header remains available
    // for output metadata, including dictionary and sample validation.
    pub(crate) fn traverse<T>(
        &mut self,
        regions: &[QueryInterval],
        unmapped: bool,
        filters: &mut [Predicate<'_>],
        count: &mut T,
        apply: impl Fn(&mut T, &SAMRecord) -> HtsResult<()> + Copy,
    ) -> HtsResult<u64> {
        self.traverse_owned(regions, unmapped, filters, count, |state, read| {
            apply(state, &read)
        })
    }

    /// Read writers hand the record to the destination, after merging and
    /// filtering in exactly the same traversal as the read-only walkers.
    pub(crate) fn traverse_owned<T>(
        &mut self,
        regions: &[QueryInterval],
        unmapped: bool,
        filters: &mut [Predicate<'_>],
        count: &mut T,
        apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    ) -> HtsResult<u64> {
        self.traverse_with_transform(regions, unmapped, filters, count, |_| Ok(()), apply)
    }

    pub(crate) fn traverse_with_transform<T>(
        &mut self,
        regions: &[QueryInterval],
        unmapped: bool,
        filters: &mut [Predicate<'_>],
        count: &mut T,
        pre: impl Fn(&mut SAMRecord) -> HtsResult<()> + Copy,
        apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    ) -> HtsResult<u64> {
        let Self {
            readers,
            indices,
            merger,
            headers,
            ..
        } = self;
        let dict = merger
            .as_ref()
            .map_or(headers[0].as_ref(), |m| m.getMergedHeader())
            .getSequenceDictionary();
        let already_checked = filters.iter().any(|f| matches!(f.filter, super::Filter::Wellformed) && !f.inverted);
        let mut filter = super::read_filter::ReadFilter::fromList(filters, dict)?;
        let mut total = 0;
        for unmapped_pass in [false, true] {
            if (unmapped_pass && !unmapped) || (!unmapped_pass && unmapped && regions.is_empty()) {
                continue;
            }
            let mut streams = Vec::with_capacity(readers.len());
            for (i, (reader, source_header)) in readers.iter_mut().zip(headers.iter()).enumerate() {
                let Some(records) = readerIterator(
                    reader, indices.get(i), regions, unmapped_pass,
                    merger.as_ref().map(|_| dict), source_header,
                )? else {
                    continue;
                };
                streams.push((source_header.clone(), records));
            }
            if streams.is_empty() {
                continue;
            }
            if let Some(merger) = merger.as_ref() {
                // Merge before filtering. HTSJDK translates colliding RG and PG
                // IDs and maps both read and mate coordinates to the merged header.
                let merged =
                    MergingSamRecordIterator::new(merger, streams, true).map_err(bad_record)?;
                total += traverse(merged, &mut filter, already_checked, count, pre, apply)?;
            } else if let Some((_, records)) = streams.pop() {
                total += traverse(records, &mut filter, already_checked, count, pre, apply)?;
            }
        }
        self.close()?;
        Ok(total)
    }
}

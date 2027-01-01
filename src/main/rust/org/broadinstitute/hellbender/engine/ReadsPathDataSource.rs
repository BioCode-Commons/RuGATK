//! ReadsPathDataSource.java — local SAM, BAM and CRAM input for native ReadWalker tools.
#![allow(non_snake_case)]
use super::{bad_record, input_error, open_source, traverse, Predicate};
use crate::failure::HtsResult;
use crate::read_input_argument_collection::BoundReadPaths;
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        FactorySamReader, MergingSamRecordIterator, QueryInterval, ReadLengthProjection, SAMFileHeader, SAMRecord,
        SAMSequenceDictionary, SamFileHeaderMerger, SamReader,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{borrow::Cow, path::Path, sync::Arc};

// ReadsPathDataSource.getIntervalsOverlappingReader and
// SamReaderQueryingIterator.prepareQueryIntervals. A given sequence index
// may represent entirely different contigs in two inputs.
fn getIntervalsOverlappingReader(
    merged: &SAMSequenceDictionary,
    reference: Option<&[(String, i32)]>,
    local: &SAMSequenceDictionary,
    regions: &[QueryInterval],
    multiple: bool,
) -> HtsResult<Vec<QueryInterval>> {
    let mut selected = Vec::with_capacity(regions.len());
    for group in regions.chunk_by(|a, b| a.referenceIndex == b.referenceIndex) {
        let index = group[0].referenceIndex;
        let name = match reference {
            Some(names) => names.get(index as usize).map(|(name, _)| name.as_str()),
            None => merged
                .getSequenceByIndex(index)
                .and_then(|seq| seq.getSequenceName()),
        }
        .ok_or_else(|| input_error("Missing sequence name"))?;
        // Only a merged source filters intervals by local dictionary. A
        // single reader reports a missing name at query preparation time.
        let Some(seq) = local.getSequence(name) else {
            if multiple {
                continue;
            }
            return Err(input_error(format!(
                "Contig {name} not present in reads sequence dictionary"
            )));
        };
        for region in group {
            if !multiple || region.end <= seq.getSequenceLength() {
                selected.push(
                    QueryInterval::new(seq.getSequenceIndex(), region.start, region.end)
                        .map_err(input_error)?,
                );
            }
        }
    }
    Ok(QueryInterval::optimizeIntervals(&mut selected))
}

pub(crate) struct ReadsPathDataSource<'a> {
    sources: Vec<HtsPath>,
    indices: Vec<Cow<'a, Path>>,
    readers: Vec<FactorySamReader<'static>>,
    headers: Vec<Arc<SAMFileHeader>>,
    merger: Option<SamFileHeaderMerger>,
    // Present only if traversal bounds use a reference whose indices have
    // not been established to match the (possibly merged) read header.
    pub(super) interval_reference: Option<Vec<(String, i32)>>,
    pub(crate) has_cram: bool,
}

impl<'a> ReadsPathDataSource<'a> {
    pub(crate) fn new(args: &'a ParsedArguments<'_>, ref_path: Option<&Path>) -> HtsResult<Self> {
        Self::open(args, ref_path, false)
    }

    pub(crate) fn open(args: &'a ParsedArguments<'_>, ref_path: Option<&Path>, nullable_cram: bool) -> HtsResult<Self> {
        Self::openBound(args, ref_path, nullable_cram, BoundReadPaths::bind(args)?)
    }

    pub(crate) fn openBound(
        args: &ParsedArguments<'_>,
        ref_path: Option<&Path>,
        nullable_cram: bool,
        bound: BoundReadPaths<'a>,
    ) -> HtsResult<Self> {
        Self::openBoundWithRegions(args, ref_path, nullable_cram, bound, false)
    }

    pub(crate) fn openBoundWithRegions(
        args: &ParsedArguments<'_>,
        ref_path: Option<&Path>,
        nullable_cram: bool,
        bound: BoundReadPaths<'a>,
        local_regions: bool,
    ) -> HtsResult<Self> {
        // GATKTool.bamIndexCachingShouldBeEnabled requires an inclusion
        // or exclusion interval. A plain scan leaves the factory default.
        let intervals = !args.values("intervals").is_empty()
            || !args.values("exclude-intervals").is_empty();
        let cache_index = intervals && args.get("disable-bam-index-caching") != Some("true");
        let stringency = args.get("read-validation-stringency");
        let warn_index_resolution = args.get("verbosity") != Some("ERROR");
        Self::newWithBoundReader(bound, ref_path, |source, path, index| {
            open_source(
                source,
                path,
                index,
                ref_path,
                match stringency {
                    // The CRAM decoder accepts an explicitly cleared policy,
                    // while the BAM reader rejects it at construction.
                    Some("null") if nullable_cram && source.isCram() => "SILENT",
                    Some(value) => value,
                    None => "SILENT",
                },
                cache_index,
                warn_index_resolution,
                local_regions,
            )
        })
    }

    pub(crate) fn newWithReader(
        args: &'a ParsedArguments<'_>,
        ref_path: Option<&Path>,
        open: impl Fn(&HtsPath, &Path, Option<&Path>) -> HtsResult<FactorySamReader<'static>>,
    ) -> HtsResult<Self> {
        Self::newWithBoundReader(BoundReadPaths::bind(args)?, ref_path, open)
    }

    fn newWithBoundReader(
        bound: BoundReadPaths<'a>,
        ref_path: Option<&Path>,
        open: impl Fn(&HtsPath, &Path, Option<&Path>) -> HtsResult<FactorySamReader<'static>>,
    ) -> HtsResult<Self> {
        let BoundReadPaths { sources, indices, index_sources } = bound;
        let has_cram = sources.iter().any(IOPath::isCram);
        if has_cram && ref_path.is_none() {
            return Err(input_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
        }
        // getReadPaths() and getReadIndexPaths() are evaluated in that
        // order before the constructor checks counts or opens the first file.
        let paths = sources.iter()
            .map(|source| source.toPath().map_err(crate::gatk_path::inputPathFailure))
            .collect::<HtsResult<Vec<_>>>()?;
        let indices = indices.iter().zip(index_sources)
            .map(|(raw, source)| {
                let path = source.toPath().map_err(crate::gatk_path::inputPathFailure)?;
                // Keep the path for lazy index I/O errors. Local arguments
                // usually already hold the exact spelling in the parser.
                let original = Path::new(raw);
                Ok(if path.as_os_str() == original.as_os_str() {
                    Cow::Borrowed(original)
                } else {
                    Cow::Owned(path.to_owned())
                })
            })
            .collect::<HtsResult<Vec<_>>>()?;
        if !indices.is_empty() && indices.len() != sources.len() {
            return Err(input_error(format!(
            "Must have the same number of BAM/CRAM/SAM paths and indices. Saw {} BAM/CRAM/SAMs but {} indices",
            sources.len(), indices.len()
        )));
        }
        let mut readers = Vec::with_capacity(sources.len());
        let mut headers = Vec::with_capacity(sources.len());
        for (i, (source, path)) in sources.iter().zip(paths).enumerate() {
            let reader = open(source, path, indices.get(i).map(Cow::as_ref))?;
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
        Ok(Self {
            sources,
            indices,
            readers,
            headers,
            merger,
            interval_reference: None,
            has_cram,
        })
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

    pub(crate) fn prepare_sam_input_at(&mut self, output: &HtsPath) {
        if let ([reader], [input]) = (self.readers.as_mut_slice(), self.sources.as_slice()) {
            // This is only an optional prefetch check. Leave provider errors
            // to createSAMWriter, which also handles CRAM and cleared paths.
            if let (Ok(input), Ok(output)) = (input.toPath(), output.toPath()) {
                crate::queryname_sam::prepareSAMInputAt(reader, input, output, 1);
            }
        }
    }

    pub(crate) fn singleSource(&self) -> Option<&HtsPath> {
        match self.sources.as_slice() {
            [source] => Some(source),
            _ => None,
        }
    }

    pub(crate) fn close(&mut self) -> HtsResult<()> {
        for reader in &mut self.readers {
            reader.close().map_err(bad_record)?;
        }
        Ok(())
    }

    pub(crate) fn getHeader(&self) -> &SAMFileHeader {
        self.merger
            .as_ref()
            .map_or(self.headers[0].as_ref(), |m| m.getMergedHeader())
    }

    pub(crate) fn getSharedHeader(&self) -> Arc<SAMFileHeader> {
        self.merger.as_ref().map_or_else(|| Arc::clone(&self.headers[0]), |m| m.sharedHeader())
    }

    pub(crate) fn setTraversalBounds(
        &self,
        regions: &[QueryInterval],
        unmapped: bool,
    ) -> HtsResult<()> {
        let Self {
            readers,
            sources,
            ..
        } = self;
        if !regions.is_empty() || unmapped {
            let mut missing = String::new();
            for (reader, source) in readers.iter().zip(sources) {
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
        }
        Ok(())
    }

    /// One optimized interval query per source for a complete assembly shard.
    /// Keep the input readers and RG/PG merger alive while the caller pulls
    /// records. Equal input paths remain independent contributing streams.
    pub(crate) fn iteratorForIntervals(
        &mut self,
        regions: &[QueryInterval],
    ) -> HtsResult<Box<dyn Iterator<Item = HtsResult<SAMRecord>> + '_>> {
        let Self { readers, indices, merger, headers, interval_reference, .. } = self;
        let dictionary = merger.as_ref()
            .map_or(headers[0].as_ref(), |m| m.getMergedHeader())
            .getSequenceDictionary();
        let mut streams = Vec::with_capacity(readers.len());
        for (i, (reader, header)) in readers.iter_mut().zip(headers.iter()).enumerate() {
            let records = if regions.is_empty() {
                reader.iterator().map_err(bad_record)?
            } else {
                let local = getIntervalsOverlappingReader(
                    dictionary, interval_reference.as_deref(), header.getSequenceDictionary(),
                    regions, merger.is_some(),
                )?;
                if local.is_empty() { continue; }
                reader.query(&local, false).map_err(|error| {
                    if let Some(path) = indices.get(i) {
                        if let Some(failure) = crate::indexed_bam_source::missingIndexError(path, &error) {
                            return failure;
                        }
                    }
                    crate::queryname_sam::reader_error(error)
                })?
            };
            streams.push((Arc::clone(header), records));
        }
        if streams.is_empty() { return Ok(Box::new(std::iter::empty())); }
        if let Some(merger) = merger.as_ref() {
            let records = MergingSamRecordIterator::new(merger, streams, true).map_err(bad_record)?;
            Ok(Box::new(records.map(|record| record.map_err(bad_record))))
        } else {
            let (_, records) = streams.pop().expect("one unmerged input stream");
            Ok(Box::new(records.map(|record| record.map_err(bad_record))))
        }
    }

    /// Check lazily on the first interval query, not when opening a reader.
    pub(crate) fn requireIndexForQuery(&self) -> HtsResult<()> {
        let mut missing = String::new();
        for (reader, file) in self.readers.iter().zip(&self.sources) {
            if !reader.hasIndex() {
                let file = std::path::absolute(file.toPath().map_err(input_error)?).map_err(input_error)?;
                missing.push_str(&format!("\nsamtools index {}", file.display()));
            }
        }
        if !missing.is_empty() {
            return Err(input_error(format!(
                "Cannot query reads data source by interval unless all files are indexed\nPlease index all input files:\n{missing}\n"
            )));
        }
        Ok(())
    }

    /// ReadsPathDataSource.query for multiple BAMs. The same readers and
    /// merger stay open for the next site. Never deduplicate equal paths:
    /// each contributes a separate sorted stream and its own RG/PG mapping.
    #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
    pub(crate) fn queryMerged(
        &mut self,
        interval: &crate::simple_interval::SimpleInterval,
    ) -> HtsResult<MergingSamRecordIterator<'_>> {
        let merger = self.merger.as_ref().ok_or("Missing header merger")?;
        self.requireIndexForQuery()?;
        let mut streams = Vec::with_capacity(self.readers.len());
        for (i, (reader, header)) in self.readers.iter_mut().zip(&self.headers).enumerate() {
            // getIntervalsOverlappingReader uses the local sequence index
            // and ignores a query extending beyond that reader's contig.
            let Some(seq) = header.getSequenceDictionary().getSequence(interval.getContig()) else {
                continue;
            };
            if interval.getEnd() > seq.getSequenceLength() {
                continue;
            }
            let query = QueryInterval::new(seq.getSequenceIndex(), interval.getStart(), interval.getEnd())
                .map_err(input_error)?;
            let records = reader.queryOverlapping(&[query]).map_err(|err| {
                if let Some(path) = self.indices.get(i) {
                    if let Some(failure) = crate::indexed_bam_source::missingIndexError(path, &err) {
                        return failure;
                    }
                }
                crate::queryname_sam::reader_error(err)
            })?;
            streams.push((Arc::clone(header), records));
        }
        MergingSamRecordIterator::new(merger, streams, true).map_err(bad_record)
    }


    /// A quiet unfiltered counter consumes neither read groups nor progress
    /// coordinates. Use the reader's checked quality view when a header lacks
    /// groups. The usual length visitor is cheaper for grouped alignments.
    pub(super) fn tryTraverseQuietLengths<T>(
        &mut self,
        filters: &mut [Predicate<'_>],
        count: &mut T,
        add: fn(&mut T, i32),
        apply: impl Fn(&mut T, &SAMRecord) -> HtsResult<()>,
    ) -> HtsResult<Option<u64>> {
        use ruhtsjdk::htsjdk::samtools::{MetricQualityView, ValidationStringency};
        let [reader] = self.readers.as_mut_slice() else { return Ok(None); };
        if filters.is_empty()
            || filters.iter().any(|p| p.inverted || !matches!(&p.filter, super::Filter::AllowAll))
            || !self.sources[0].isBam()
            || !self.headers[0].getReadGroups().is_empty()
            || reader.isAsynchronous()
            || reader.underlyingReader().getValidationStringency() != ValidationStringency::SILENT
        {
            return Ok(None);
        }
        let dict = self.headers[0].getSequenceDictionary();
        let mut filter = super::read_filter::ReadFilter::fromList(filters, dict)?;
        reader.prepare_packed_bam_scan(0);
        let mut total = 0;
        for item in reader.iterator().map_err(bad_record)?.into_metric_qualities() {
            let row = item.map_err(bad_record)?;
            total += 1;
            match row.metric_quality_view().expect("metric iterator only returns packed or full reads") {
                // The reader has established exact base and quality counts
                // and checked the CIGAR and reference span for this layout.
                MetricQualityView::Packed { qualities, .. } => add(count, qualities.len() as i32),
                MetricQualityView::Full(read) => {
                    if !filter.test(read)? { continue; }
                    if super::mapped(read) {
                        read.getAlignmentEnd().map_err(super::alignment_end_failure)?;
                    }
                    apply(count, read)?;
                }
            }
        }
        reader.close().map_err(bad_record)?;
        Ok(Some(total))
    }

    // Checked local frames establish the length, alignment and quality
    // predicates. A missing group is still a normal Wellformed rejection.
    // Other filters and inverted conditions use the ordinary traversal.
    pub(super) fn tryTraverseReadLengths(
        &mut self,
        filters: &mut [Predicate<'_>],
        mut accept: impl FnMut(&ReadLengthProjection, &SAMSequenceDictionary) -> HtsResult<()>,
    ) -> HtsResult<Option<u64>> {
        let [reader] = self.readers.as_mut_slice() else { return Ok(None); };
        if filters.is_empty() { return Ok(None); }
        let mut already_checked = false;
        for predicate in filters.iter() {
            match (&predicate.filter, predicate.inverted) {
                (super::Filter::Wellformed, false) => already_checked = true,
                (super::Filter::AllowAll, false) => {}
                _ => return Ok(None),
            }
        }
        let dict = self.headers[0].getSequenceDictionary();
        let mut filter = super::read_filter::ReadFilter::fromList(filters, dict)?;
        let mut total = 0;
        let mut missing = 0;
        let consumed = reader.try_length_projection(|row| {
            total += 1;
            if already_checked && matches!(&row, ReadLengthProjection::SingleMatch { grouped: false, .. }) {
                missing += 1;
                return Ok(());
            }
            if let ReadLengthProjection::Full(read) = &row {
                if !filter.test(read)? {
                    return Ok(());
                }
                // Mirror ReadWalker::traverse for an unfiltered full row.
                // A malformed mapped CIGAR must still fail before counting.
                // Counts discard the end. A verified single full-length M
                // has a valid CIGAR and no CG extension. Reuse the filter's
                // SILENT-frame check without requiring qualities to exist.
                // Any unproven layout must still run the ordinary decoder.
                if !already_checked && super::mapped(read)
                    && super::wellformed::single_match_quality_count(read).is_none()
                {
                    read.getAlignmentEnd().map_err(super::alignment_end_failure)?;
                }
            }
            // Both counters finish using a row synchronously. Leave the
            // full fallback record in its original visitor until it drops.
            accept(&row, dict)
        }, bad_record)?;
        if !consumed {
            return Ok(None);
        }
        if missing != 0 {
            // Earlier AllowAll leaves accept every row. As with a fully
            // decoded record only the first Wellformed filter rejects it.
            if let Some(first) = filters.iter_mut().find(|p| matches!(p.filter, super::Filter::Wellformed)) {
                first.addProjectedRejections(missing);
            }
        }
        reader.close().map_err(bad_record)?;
        Ok(Some(total))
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
        self.traverse_until(regions, unmapped, filters, count, pre, apply, |_, _| false)
    }

    /// PartialReadWalker exits on the next accepted record. Stop both the
    /// current iterator and any pending unmapped pass before closing readers.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn traverse_until<T>(
        &mut self,
        regions: &[QueryInterval],
        unmapped: bool,
        filters: &mut [Predicate<'_>],
        count: &mut T,
        pre: impl Fn(&mut SAMRecord) -> HtsResult<()> + Copy,
        apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
        stop: impl Fn(&T, &SAMRecord) -> bool + Copy,
    ) -> HtsResult<u64> {
        let Self {
            readers,
            indices,
            merger,
            headers,
            interval_reference,
            ..
        } = self;
        let dict = merger
            .as_ref()
            .map_or(headers[0].as_ref(), |m| m.getMergedHeader())
            .getSequenceDictionary();
        let already_checked = filters.iter().any(|f| matches!(f.filter, super::Filter::Wellformed) && !f.inverted);
        let mut filter = super::read_filter::ReadFilter::fromList(filters, dict)?;
        // Only prepareIteratorsForTraversal calls getIntervalsOverlappingReader.
        // For multiple readers and an unmapped-only traversal its interval
        // list is null. Index checks, output setup and filter initialization
        // have already completed by the time the stream is requested.
        if merger.is_some() && unmapped && regions.is_empty() {
            return Err(crate::queryname_sam::exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.util.List.stream()" because "queryIntervals" is null"#,
            ));
        }
        let mut total = 0;
        for unmapped_pass in [false, true] {
            if (unmapped_pass && !unmapped) || (!unmapped_pass && unmapped && regions.is_empty()) {
                continue;
            }
            let mut streams = Vec::with_capacity(readers.len());
            for (i, (reader, source_header)) in readers.iter_mut().zip(headers.iter()).enumerate() {
                let query_error = |e: ruhtsjdk::htsjdk::samtools::SamReaderError| {
                    // BAMFileReader.getIndexType checks the suffix before file I/O.
                    if e.className() == "htsjdk.samtools.SAMFormatException" {
                        return crate::queryname_sam::reader_error(e);
                    }
                    if let Some(path) = indices.get(i) {
                        if let Some(failure) = crate::indexed_bam_source::missingIndexError(path, &e) {
                            return failure;
                        }
                    }
                    bad_record(e)
                };
                let records = if unmapped_pass {
                    reader.queryUnmapped().map_err(query_error)?
                } else if regions.is_empty() {
                    reader.iterator().map_err(bad_record)?
                } else if merger.is_none() && interval_reference.is_none() {
                    reader.query(regions, false).map_err(query_error)?
                } else {
                    let local = getIntervalsOverlappingReader(
                        dict,
                        interval_reference.as_deref(),
                        source_header.getSequenceDictionary(),
                        regions,
                        merger.is_some(),
                    )?;
                    if local.is_empty() {
                        continue;
                    }
                    reader.query(&local, false).map_err(query_error)?
                };
                streams.push((source_header.clone(), records));
            }
            if streams.is_empty() {
                continue;
            }
            let (seen, done) = if let Some(merger) = merger.as_ref() {
                // Merge before filtering. HTSJDK translates colliding RG and PG
                // IDs and maps both read and mate coordinates to the merged header.
                let merged =
                    MergingSamRecordIterator::new(merger, streams, true).map_err(bad_record)?;
                traverse(merged, &mut filter, already_checked, count, pre, apply, stop)?
            } else if let Some((_, records)) = streams.pop() {
                traverse(records, &mut filter, already_checked, count, pre, apply, stop)?
            } else {
                continue;
            };
            total += seen;
            if done {
                break;
            }
        }
        for reader in readers {
            reader.close().map_err(bad_record)?;
        }
        Ok(total)
    }
}

//! ReadsPathDataSource.java — local SAM, BAM and CRAM input for native ReadWalker tools.
#![allow(non_snake_case)]
use super::{bad_record, input_error, open_source, traverse, Predicate};
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        FactorySamReader, MergingSamRecordIterator, QueryInterval, SAMFileHeader, SAMRecord,
        SAMSequenceDictionary, SamFileHeaderMerger, SamReader,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{path::Path, sync::Arc};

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

pub(crate) struct ReadsPathDataSource<'a> {
    sources: Vec<HtsPath>,
    indices: &'a [String],
    readers: Vec<FactorySamReader<'static>>,
    headers: Vec<Arc<SAMFileHeader>>,
    merger: Option<SamFileHeaderMerger>,
    pub(crate) has_cram: bool,
}

impl<'a> ReadsPathDataSource<'a> {
    pub(crate) fn new(args: &'a ParsedArguments<'_>, ref_path: Option<&Path>) -> HtsResult<Self> {
        Self::open(args, ref_path, false)
    }

    pub(crate) fn open(args: &'a ParsedArguments<'_>, ref_path: Option<&Path>, nullable_cram: bool) -> HtsResult<Self> {
        Self::newWithReader(args, ref_path, |source, input, index| {
            open_source(
                source,
                input,
                index,
                ref_path,
                match args.get("read-validation-stringency") {
                    // The CRAM decoder accepts an explicitly cleared policy,
                    // while the BAM reader rejects it at construction.
                    Some("null") if nullable_cram && source.isCram() => "SILENT",
                    Some(value) => value,
                    None => "SILENT",
                },
                args.get("disable-bam-index-caching") != Some("true"),
                args.get("verbosity") != Some("ERROR"),
            )
        })
    }

    pub(crate) fn newWithReader(
        args: &'a ParsedArguments<'_>,
        ref_path: Option<&Path>,
        open: impl Fn(&HtsPath, &str, Option<&str>) -> HtsResult<FactorySamReader<'static>>,
    ) -> HtsResult<Self> {
        let inputs = args.values("input");
        let indices = args.values("read-index");
        let sources = inputs
            .iter()
            .map(|input| HtsPath::new(input).map_err(input_error))
            .collect::<HtsResult<Vec<_>>>()?;
        let has_cram = sources.iter().any(IOPath::isCram);
        if has_cram && ref_path.is_none() {
            return Err(input_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
        }
        if !indices.is_empty() && indices.len() != sources.len() {
            return Err(input_error(format!(
            "Must have the same number of BAM/CRAM/SAM paths and indices. Saw {} BAM/CRAM/SAMs but {} indices",
            sources.len(), indices.len()
        )));
        }
        let mut readers = Vec::with_capacity(sources.len());
        let mut headers = Vec::with_capacity(sources.len());
        for (i, source) in sources.iter().enumerate() {
            let reader = open(source, &inputs[i], indices.get(i).map(String::as_str))?;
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

    pub(crate) fn setTraversalBounds(
        &self,
        regions: &[QueryInterval],
        unmapped: bool,
    ) -> HtsResult<()> {
        let Self {
            readers,
            sources,
            merger,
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
            if merger.is_some() && regions.is_empty() {
                // ReadsPathDataSource.getIntervalsOverlappingReader calls
                // queryIntervals.stream() on null in the unmapped-only case.
                return Err(crate::queryname_sam::exception(
                    "java.lang.NullPointerException",
                    r#"Cannot invoke "java.util.List.stream()" because "queryIntervals" is null"#,
                ));
            }
        }
        Ok(())
    }

    /// ReadsPathDataSource.query for multiple BAMs. The same readers and
    /// merger stay open for the next site. Never deduplicate equal paths:
    /// each contributes a separate sorted stream and its own RG/PG mapping.
    #[cfg(all(feature = "jvm-free", feature = "bwa-index", feature = "gkl-bgzf",
              not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
    pub(crate) fn queryMerged(
        &mut self,
        interval: &crate::simple_interval::SimpleInterval,
    ) -> HtsResult<MergingSamRecordIterator<'_>> {
        let merger = self.merger.as_ref().ok_or("Missing header merger")?;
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
                if let Some(index) = self.indices.get(i).and_then(|p| HtsPath::new(p).ok()) {
                    if let Ok(path) = index.toPath() {
                        if let Some(failure) = crate::indexed_bam_source::missingIndexError(path, &err) {
                            return failure;
                        }
                    }
                }
                crate::queryname_sam::reader_error(err)
            })?;
            streams.push((Arc::clone(header), records));
        }
        MergingSamRecordIterator::new(merger, streams, true).map_err(bad_record)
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
                let query_error = |e: ruhtsjdk::htsjdk::samtools::SamReaderError| {
                    // BAMFileReader.getIndexType checks the suffix before file I/O.
                    if e.className() == "htsjdk.samtools.SAMFormatException" {
                        return crate::queryname_sam::reader_error(e);
                    }
                    if let Some(index) = indices.get(i).and_then(|raw| HtsPath::new(raw).ok()) {
                        if let Ok(path) = index.toPath() {
                            if let Some(failure) = crate::indexed_bam_source::missingIndexError(path, &e) {
                                return failure;
                            }
                        }
                    }
                    bad_record(e)
                };
                let records = if unmapped_pass {
                    reader.queryUnmapped().map_err(query_error)?
                } else if regions.is_empty() {
                    reader.iterator().map_err(bad_record)?
                } else if merger.is_none() {
                    reader.query(regions, false).map_err(query_error)?
                } else {
                    let local = getIntervalsOverlappingReader(
                        dict,
                        source_header.getSequenceDictionary(),
                        regions,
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

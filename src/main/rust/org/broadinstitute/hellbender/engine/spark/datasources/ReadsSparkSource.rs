//! Local ReadsSparkSource backed by RuHTSJDK. For count reductions the
//! partition order is immaterial. Retain record boundaries, query intervals
//! and filter semantics while parallelizing the single-use BAM decoder.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::{open_bound_reader, read_filter::ReadFilter, Filter},
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        FactorySamReader, GroupOrder, QueryInterval, SAMFileHeader, SAMRecord, SamReader, SortOrder,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{path::Path, sync::Arc};

pub(crate) struct ReadsSparkSource {
    reader: FactorySamReader<'static>,
    header: Arc<SAMFileHeader>,
    pub(crate) isCram: bool,
    isBam: bool,
    pub(crate) readNameGrouped: bool,
    tasks: usize,
    pub(crate) transform: Option<Box<dyn FnMut(&mut SAMRecord) -> HtsResult<()> + Send>>,
}

/// Disq's indexed BAM reader asks for a chunk per physical split, even
/// when a sparse index maps several consecutive splits to empty chunks.
/// Keep the original split number for Spark's grouping and range sampling.
pub(crate) struct IndexedBamSplits {
    ranges: Vec<(u64, u64, usize)>,
    current: usize,
}

impl IndexedBamSplits {
    pub(crate) fn open(path: &Path, length: u64, split: u64, count: usize) -> HtsResult<Self> {
        use ruhtsjdk::htsjdk::samtools::SBIIndex;
        let index = SBIIndex::load(path).map_err(user)?;
        let mut ranges = Vec::new();
        for partition in 0..count {
            let start = partition as u64 * split;
            let end = if partition + 1 == count { length } else { start + split };
            if let Some(chunk) = index.getChunk(start as i64, end as i64).map_err(user)? {
                ranges.push((chunk.getChunkStart() as u64, chunk.getChunkEnd() as u64, partition));
            }
        }
        Ok(Self { ranges, current: 0 })
    }

    pub(crate) fn partition(&mut self, read: &SAMRecord) -> HtsResult<usize> {
        let offset = ReadsSparkSource::virtualOffset(read)?;
        while let Some(&(start, end, id)) = self.ranges.get(self.current) {
            if offset < start {
                break;
            }
            if offset < end {
                return Ok(id);
            }
            self.current += 1;
        }
        Err(Failure(69, "Record outside the indexed BAM split ranges.".into()))
    }
}

impl ReadsSparkSource {
    pub(crate) fn checkCramReference<'p>(
        input: &HtsPath,
        reference: Option<&'p Path>,
    ) -> HtsResult<Option<&'p Path>> {
        let twoBit = reference.is_some_and(|path| {
            path.as_os_str().as_encoded_bytes().ends_with(
                crate::two_bit_reference::TWO_BIT_EXTENSION.as_bytes(),
            )
        });
        if input.isCram() && twoBit {
            return Err(user("A 2bit file cannot be used as a CRAM file reference"));
        }
        // A two-bit source belongs to the Spark traversal only. Supplying it
        // to HTSJDK's CRAM reference factory would make even a BAM require
        // a FASTA index.
        Ok(if twoBit { None } else { reference })
    }

    pub(crate) fn new(
        input: &str,
        args: &ParsedArguments,
        reference: Option<&Path>,
        workers: usize,
        splitSize: i32,
    ) -> HtsResult<Self> {
        Self::withIndex(
            input,
            args,
            reference,
            workers,
            splitSize,
            args.get("read-index"),
        )
    }

    pub(crate) fn withIndex(
        input: &str,
        args: &ParsedArguments,
        reference: Option<&Path>,
        workers: usize,
        splitSize: i32,
        index: Option<&str>,
    ) -> HtsResult<Self> {
        let spec = HtsPath::new(input).map_err(user)?;
        let policy = args.get("read-validation-stringency").unwrap_or("SILENT");
        Self::withSource(&spec, policy, reference, workers, splitSize, index)
    }

    pub(crate) fn withSource(
        spec: &HtsPath,
        policy: &str,
        reference: Option<&Path>,
        workers: usize,
        splitSize: i32,
        index: Option<&str>,
    ) -> HtsResult<Self> {
        let reference = Self::checkCramReference(spec, reference)?;
        let input = spec.getRawInputString();
        // Disq passes the raw string to Hadoop Path. In a local file URI
        // '?', '#' and percent escapes are literal parts of the filename.
        // Never reinterpret a nonempty authority as a local pathname.
        let local = input
            .strip_prefix("file:")
            .map(|name| name.strip_prefix("//").unwrap_or(name))
            .filter(|name| name.starts_with('/'));
        let literal;
        let source = if let Some(name) = local.filter(|name| name.contains(['?', '#', '%'])) {
            literal = HtsPath::new(name).map_err(user)?;
            &literal
        } else {
            spec
        };
        let path = source.toPath().map_err(user)?;
        if !path.exists() {
            let file = local.map(|name| format!("file:{name}"));
            let file = file.as_deref().unwrap_or(input);
            return Err(user(format!(
                "Failed to read bam header from {input}\n Caused by:File {file} does not exist"
            )));
        }
        // Disq checks existence before inferring the format from the raw
        // extension. A suffix like ".bam?q" is not a recognized extension,
        // even when there is a readable BAM at that literal path.
        if input.rsplit_once('.').is_some_and(|(_, ext)| ext.contains(['?', '#'])) {
            return Err(user(format!(
                "Failed to read bam header from {input}\n Caused by:Cannot find format extension for {input}"
            )));
        }
        let tasks = if splitSize > 0 {
            workers.min(
                path.metadata()
                    .map_err(user)?
                    .len()
                    .div_ceil(splitSize as u64) as usize,
            )
        } else {
            workers
        };
        let reader = open_bound_reader(source, index, reference, policy, true)?;
        let header = reader
            .getSharedFileHeader()
            .ok_or_else(|| user("Missing alignment header."))?;
        let readNameGrouped = header.getSortOrder() == SortOrder::queryname
            || header.getGroupOrder() == GroupOrder::query;
        // GATKSparkTool.createHeaderMerger is used even for one alignment
        // file. The merged RG order determines both row and histogram
        // column order in multi-sample metrics.
        let header = crate::gatk_tool_native::createHeaderMerger(vec![header])?.sharedHeader();
        Ok(Self {
            reader,
            header,
            isCram: spec.isCram(),
            isBam: spec.isBam(),
            readNameGrouped,
            tasks,
            transform: None,
        })
    }

    pub(crate) fn getHeader(&self) -> &SAMFileHeader {
        &self.header
    }

    pub(crate) fn getInputHeader(&self) -> HtsResult<&SAMFileHeader> {
        self.reader
            .getFileHeader()
            .ok_or_else(|| user("Missing alignment header."))
    }

    pub(crate) fn sharedHeader(&self) -> Arc<SAMFileHeader> {
        self.header.clone()
    }

    pub(crate) fn hasIndex(&self) -> bool {
        self.reader.hasIndex()
    }

    pub(crate) fn fixPartitionsIfQueryGrouped(
        &self,
    ) -> Option<crate::spark_utils::QueryGroupedPartitions> {
        self.readNameGrouped.then(Default::default)
    }

    /// Local Disq input splits. Hadoop folds tails of at most ten percent
    /// into the previous split, while NIO emits the final partial split.
    pub(crate) fn bamPartitionLayout(length: u64, split: i32, nio: bool) -> (u64, usize) {
        let size = match (nio, split) {
            (true, n) if n > 0 => n as u64,
            (true, _) => 128 << 20,
            (false, n) if n > 0 => (n as u64).min(32 << 20),
            (false, _) => 32 << 20,
        };
        let adjusted = if nio {
            length
        } else {
            length.saturating_sub(size / 10)
        };
        (size, adjusted.div_ceil(size).max(1) as usize)
    }

    /// Keep the physical split number even for splits with no BGZF block
    /// start. BAM virtual offsets store the block address in their high bits.
    pub(crate) fn bamPartitionIndex(
        read: &SAMRecord,
        split: u64,
        count: usize,
    ) -> HtsResult<usize> {
        if count == 1 {
            return Ok(0);
        }
        let offset = Self::virtualOffset(read)?;
        Ok(((offset >> 16) / split).min((count - 1) as u64) as usize)
    }

    fn virtualOffset(read: &SAMRecord) -> HtsResult<u64> {
        Ok(read
            .getFileSource()
            .and_then(|source| source.getFilePointer())
            .ok_or_else(|| Failure(69, "Missing BAM source offset for Spark partition".into()))?
            .getFirstOffset() as u64)
    }

    // Disq splits BAM at the first complete record in a BGZF block
    // beginning in each file split. Only consumers preserving partition
    // boundaries need the source virtual offsets on each record.
    pub(crate) fn includeFileSource(&mut self) -> HtsResult<()> {
        use ruhtsjdk::htsjdk::samtools::{SamReaderFactory, SamReaderFactoryOption};
        SamReaderFactory::makeDefault()
            .enable([SamReaderFactoryOption::INCLUDE_SOURCE_IN_RECORDS])
            .reapplyOptions(&mut self.reader)
            .map_err(user)
    }

    /// Read one physical BAM span, allowing a consumer to stop after its first
    /// query-name group. The SDK iterator retains its normal one-record
    /// lookahead; later groups are not eagerly decoded by this adapter.
    pub(crate) fn readBamSpanUntil(
        &mut self,
        span: &ruhtsjdk::htsjdk::samtools::BAMFileSpan,
        mut accept: impl FnMut(SAMRecord) -> HtsResult<bool>,
    ) -> HtsResult<()> {
        let mut stream = self.reader.indexing().iteratorForSpan(span)
            .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
        for result in stream.by_ref() {
            let read = result.map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
            if !accept(read)? { break; }
        }
        stream.close();
        Ok(())
    }

    pub(crate) fn getParallelReads(
        self,
        filters: Vec<(Filter<'_>, bool)>,
        intervals: Option<&[SimpleInterval]>,
        unmapped: bool,
        map: impl Fn(&SAMRecord) -> HtsResult<i64>,
    ) -> HtsResult<i64> {
        let mut count = 0i64;
        self.forEachRead(filters, intervals, unmapped, |read| {
            count = count.wrapping_add(map(read)?);
            Ok(())
        })?;
        Ok(count)
    }

    // The quality-only traversal does not expose the records after the
    // callback. Keep the full iterator for queries, filters and transforms.
    pub(crate) fn forEachQuality(
        mut self,
        filters: Vec<(Filter<'_>, bool)>,
        intervals: Option<&[SimpleInterval]>,
        unmapped: bool,
        mut accept: impl FnMut(ruhtsjdk::htsjdk::samtools::MetricQualityView<'_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        use ruhtsjdk::htsjdk::samtools::{MetricQualityView, ValidationStringency};
        // The compact view only supports synchronous SILENT scans. Prefer
        // the ordinary iterator for read-group data, where trying to project
        // complex tag tables can duplicate work on every record.
        if !self.isBam || self.tasks > 1 || intervals.is_some() || unmapped
            || self.transform.is_some()
            || !self.header.getReadGroups().is_empty()
            || self.reader.isAsynchronous()
            || self.reader.underlyingReader().getValidationStringency() != ValidationStringency::SILENT
            || filters.iter().any(|(f, inverted)| *inverted || !matches!(f, Filter::AllowAll))
        {
            return self.forEachRead(filters, intervals, unmapped, |read| {
                accept(MetricQualityView::Full(read))
            });
        }
        self.reader.prepare_packed_bam_scan(0);
        let stream = self.reader.iterator().map_err(user)?.into_metric_qualities();
        for result in stream {
            let read = result.map_err(|e| Failure(3, e.to_string()))?;
            accept(read.metric_quality_view().ok_or("Missing metric quality fields")?)?;
        }
        self.reader.close().map_err(user)
    }

    pub(crate) fn forEachRead(
        self,
        filters: Vec<(Filter<'_>, bool)>,
        intervals: Option<&[SimpleInterval]>,
        unmapped: bool,
        mut accept: impl FnMut(&SAMRecord) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.forEachOwnedRead(filters, intervals, unmapped, |read| accept(&read))
    }

    pub(crate) fn forEachOwnedRead(
        mut self,
        mut filters: Vec<(Filter<'_>, bool)>,
        intervals: Option<&[SimpleInterval]>,
        unmapped: bool,
        mut accept: impl FnMut(SAMRecord) -> HtsResult<()>,
    ) -> HtsResult<()> {
        filters.retain(|(f, inverted)| *inverted || !matches!(f, Filter::AllowAll));
        let dict = self.header.getSequenceDictionary();
        let mut filter = ReadFilter::fromList(&mut filters, dict)?;
        let mut queries = intervals
            .unwrap_or_default()
            .iter()
            .map(|interval| {
                QueryInterval::new(
                    dict.getSequenceIndex(interval.getContig()),
                    interval.getStart(),
                    interval.getEnd(),
                )
                .map_err(user)
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let regions = QueryInterval::optimizeIntervals(&mut queries);
        if intervals.is_none() {
            self.reader
                .prepare_sequential_bam_scan(self.tasks.saturating_sub(1));
        } else {
            self.reader.prepare_packed_bam_queries();
        }
        for unplaced in [false, true] {
            if unplaced && !unmapped || !unplaced && intervals.is_some() && regions.is_empty() {
                continue;
            }
            let stream = if unplaced {
                self.reader.queryUnmapped()
            } else if intervals.is_none() {
                self.reader.iterator()
            } else {
                self.reader.query(&regions, false)
            }
            .map_err(user)?;
            for result in stream {
                let mut read = result.map_err(|e| Failure(3, e.to_string()))?;
                if !filter.test(&read)? {
                    continue;
                }
                if let Some(map) = &mut self.transform {
                    map(&mut read)?;
                }
                accept(read)?;
            }
        }
        self.reader.close().map_err(user)
    }
}

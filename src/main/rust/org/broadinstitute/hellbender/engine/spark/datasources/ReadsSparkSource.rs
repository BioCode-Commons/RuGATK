//! Local ReadsSparkSource backed by RuHTSJDK. For count reductions the
//! partition order is immaterial. Retain record boundaries, query intervals
//! and filter semantics while parallelizing the single-use BAM decoder.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::{open_reader, read_filter::ReadFilter, Filter},
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::IOUtil, FactorySamReader, GroupOrder, QueryInterval, SAMFileHeader, SAMRecord, SamReader, SortOrder,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{path::Path, sync::Arc};

pub(crate) struct ReadsSparkSource {
    reader: FactorySamReader<'static>,
    header: Arc<SAMFileHeader>,
    pub(crate) isCram: bool,
    pub(crate) readNameGrouped: bool,
    tasks: usize,
    pub(crate) transform: Option<Box<dyn FnMut(&mut SAMRecord) -> HtsResult<()> + Send>>,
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
        if input.isCram() {
            if reference.is_none() {
                return Err(user("A reference is required for CRAM input"));
            }
            if twoBit {
                return Err(user("A 2bit file cannot be used as a CRAM file reference"));
            }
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
        // GATKSparkTool passes only the reads path to Disq, even when
        // ReadInputArgumentCollection bound an explicit read index. Both
        // the header and interval traversal discover the companion index.
        Self::withIndex(input, args, reference, workers, splitSize, None)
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
        let reference = Self::checkCramReference(&spec, reference)?;
        let path = Self::localInputPath(&spec, "read bam header", false)?;
        Self::openResolved(&spec, path, args, reference, workers, splitSize, index)
    }

    // CompareDuplicatesSpark supplies its second file directly to Disq.
    // Unlike the primary input, it has no preceding Hadoop header read.
    pub(crate) fn openParallelReads(
        spec: &HtsPath, args: &ParsedArguments, workers: usize, splitSize: i32,
    ) -> HtsResult<Self> {
        Self::checkCramReference(spec, None)?;
        let path = Self::localInputPath(spec, "load reads", args.get("use-nio") == Some("true"))?;
        Self::openResolved(spec, path, args, None, workers, splitSize, None)
    }

    fn escapedFileURI(input: &str) -> bool {
        input.starts_with("file:/") && input.contains('%')
    }

    // LocusWalkerSpark otherwise opens its own readers. Only escaped
    // file URIs need a separate comparison with Hadoop's literal path.
    pub(crate) fn checkHadoopHeaderPath(input: &str) -> HtsResult<()> {
        if Self::escapedFileURI(input) {
            let spec = HtsPath::new(input).map_err(user)?;
            Self::localInputPath(&spec, "read bam header", false)?;
        }
        Ok(())
    }

    fn localInputPath<'p>(spec: &'p HtsPath, action: &str, useNio: bool) -> HtsResult<&'p Path> {
        let input = spec.getRawInputString();
        if useNio {
            Self::checkNioPath(input)?;
        }
        let path = spec.toPath().map_err(user)?;
        // Hadoop Path(String) treats a percent escape as literal filename bytes.
        if !useNio && Self::escapedFileURI(input) {
            let literal = Self::hadoopLocalPath(input);
            if !literal.exists() {
                return Err(user(format!(
                    "Failed to {action} from {input}\n Caused by:File file:{} does not exist",
                    literal.display()
                )));
            }
            if literal != path {
                return Err(Failure(69, "Ambiguous escaped Hadoop and NIO input paths.".into()));
            }
        }
        if !path.exists() {
            return Err(user(format!(
                "Failed to {action} from {input}\n Caused by:File {input} does not exist"
            )));
        }
        Ok(path)
    }

    fn openResolved(
        spec: &HtsPath,
        path: &Path,
        args: &ParsedArguments,
        reference: Option<&Path>,
        workers: usize,
        splitSize: i32,
        index: Option<&str>,
    ) -> HtsResult<Self> {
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
        let reader = open_reader(
            spec.getRawInputString(),
            index,
            reference,
            args.get("read-validation-stringency").unwrap_or("SILENT"),
            true,
        )?;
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

    pub(crate) fn hadoopLocalPath(uri: &str) -> &Path {
        Path::new(uri.strip_prefix("file://").or_else(|| uri.strip_prefix("file:")).unwrap_or(uri))
    }

    // Disq parses the original input as a URI on the NIO path, before
    // the first Spark action and before output staging.
    pub(crate) fn checkNioPath(raw: &str) -> HtsResult<()> {
        let failed = |message: &str| user(format!(
            "Failed to load reads from {raw}\n Caused by:{message}"
        ));
        let path = raw.split(['?', '#']).next().unwrap_or_default();
        if let Some(i) = path.find(['[', ']']) {
            let pos = path[..i].encode_utf16().count();
            return Err(failed(&format!("Illegal character in path at index {pos}: {raw}")));
        }
        if let Err(e) = IOUtil::getPath(raw) {
            if e.getMessage().contains(" at index ") {
                return Err(failed(e.getMessage()));
            }
        }
        Ok(())
    }

    // Disq checks the index for any non-null traversal, even when
    // exclusions leave only unmapped reads. A whole-file scan passes None.
    pub(crate) fn checkIntervalIndex(
        &self, args: &ParsedArguments<'_>, intervals: Option<&[SimpleInterval]>,
    ) -> HtsResult<()> {
        let useNio = args.get("use-nio") == Some("true");
        if useNio {
            Self::checkNioPath(args.get("input").ok_or("Missing reads")?)?;
        }
        if intervals.is_some() && !self.hasIndex() {
            let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
            Self::checkUnindexedInput(&input, useNio)?;
        }
        Ok(())
    }

    pub(crate) fn checkUnindexedInput(input: &HtsPath, useNio: bool) -> HtsResult<()> {
        if input.isBam() {
            return Err(Self::missingIndexError(input, useNio));
        }
        Ok(())
    }

    pub(crate) fn missingIndexError(input: &HtsPath, useNio: bool) -> Failure {
        // Disq retains the input spelling for a local BAM opened with NIO.
        // Preserve the qualified path on other readers' existing error paths.
        let path = if useNio && input.isBam() {
            input.getRawInputString().to_owned()
        } else {
            input.getURI().replacen("file:///", "file:/", 1)
        };
        Failure(3, format!(
            "java.lang.IllegalArgumentException: Intervals set but no index file found for {path}"
        ))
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
        let offset = read
            .getFileSource()
            .and_then(|source| source.getFilePointer())
            .ok_or_else(|| Failure(69, "Missing BAM source offset for Spark partition".into()))?
            .getFirstOffset() as u64;
        Ok(((offset >> 16) / split).min((count - 1) as u64) as usize)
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

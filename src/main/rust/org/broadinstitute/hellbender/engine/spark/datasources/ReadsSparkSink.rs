//! Local Spark SAM/BAM output with partition-aware BGZF and index merging.
#![allow(non_snake_case)]
use crate::{
    non_checksum_local_file_system::OutputPermissions,
    failure::{Failure, HtsResult},
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    headerless_sam_record_coordinate_comparator::HeaderlessSAMRecordCoordinateComparator,
    reads_spark_source::ReadsSparkSource,
    reads_write_format::ReadsWriteFormat,
    spark_utils::sortUsingElementsAsKeys,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        seekablestream::SeekableMemoryStream,
        util::{
            BinaryCodec, BlockCompressedOutputStream, BlockCompressedStreamConstants, FormatUtil,
        },
        BAMFileWriter, BAMIndexMerger, BAMRecordCodec, BAMStreamWriter, SAMFileHeader, SAMRecord,
        SAMRecordComparator, SAMRecordQueryNameComparator, SAMSortOrderChecker, SAMTextHeaderCodec,
        SBIIndex, SBIIndexMerger, SBIIndexWriter, SortOrder,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    cell::RefCell,
    fmt::Display,
    fs::{self, File},
    io::{BufWriter, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

pub(crate) const ARGUMENTS: [Spec<'static>; 7] = [
    Spec::new("sharded-output", "", true, false),
    Spec::new("output-shard-tmp-dir", "", false, false),
    Spec::new("num-reducers", "", false, false),
    Spec::new("create-output-bam-index", "OBI", true, false),
    Spec::new("create-output-bam-splitting-index", "", true, false),
    Spec::new("splitting-index-granularity", "", false, false),
    Spec::new("output-cram-version", "", false, false),
];

// HTSJDK 5 retains its bundled libdeflate factory when CommandLineProgram
// skips IntelDeflaterFactory. Only register this switch on paths that pass
// it to every BGZF writer, including sharded BAM output.
#[cfg(feature = "htsjdk-libdeflate")]
pub(crate) const USE_JDK_DEFLATER: Spec<'static> =
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false);

fn internal(e: impl Display) -> Failure {
    Failure(3, e.to_string())
}
fn suffix(path: &Path, ext: &str) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(ext);
    PathBuf::from(name)
}

fn splittingIndexGranularity(value: Option<&str>) -> HtsResult<i64> {
    let Some(raw) = value else {
        return Ok(SBIIndexWriter::<File>::DEFAULT_GRANULARITY);
    };
    let n = FormatUtil::new().parseLong(raw).map_err(|_|Failure(1,format!(
        "Argument splitting-index-granularity has a bad value: {raw}. Failure constructing 'Long' from the string '{raw}'.")))?;
    if n < 1 {
        return Err(Failure(1,format!("Argument splitting-index-granularity has a bad value: {n}. minimum allowed value 1.0")));
    }
    Ok(n)
}

#[derive(Clone, Copy)]
pub(crate) struct WriteArguments {
    pub(crate) permissions: OutputPermissions,
    useJdkDeflater: bool,
    granularity: i64,
    reducers: i32,
    pub(crate) precedingRdds: u32,
}
impl WriteArguments {
    pub(crate) fn explicitSingleReducer(&self) -> bool {
        self.reducers == 1
    }

    /// Hadoop resolves a supplied mask after Spark context creation.
    /// Keep the typed arguments already bound by the command line parser.
    pub(crate) fn withUMask(mut self, mask: Option<&str>) -> HtsResult<Self> {
        if mask.is_some() {
            self.permissions = OutputPermissions::getUMask(mask).map_err(internal)?;
        }
        Ok(self)
    }

    pub(crate) fn getRecommendedNumReducers(&self, length: u64) -> usize {
        if self.reducers == 0 {
            1 + (length / (10 * 1024 * 1024)) as usize
        } else {
            self.reducers.max(1) as usize
        }
    }
}

/// Consume only the property implemented by this sink. Other Spark settings
/// still pass through the normal SparkContextFactory validation.
pub(crate) fn takeUMask<'a>(properties: &mut Vec<(&'a str, &'a str)>) -> HtsResult<Option<&'a str>> {
    Ok(properties.iter().position(|(key, _)| *key == OutputPermissions::PROPERTY)
        .map(|i| properties.remove(i).1))
}

pub(crate) fn validateArguments(args: &ParsedArguments) -> HtsResult<WriteArguments> {
    validateOutput(args, None)
}

pub(crate) fn validateOutputMutex(args: &ParsedArguments) -> HtsResult<()> {
    if args.has("sharded-output") && args.has("output-shard-tmp-dir") {
        return Err(Failure(1,"Argument 'sharded-output' cannot be used in conjunction with argument(s) output-shard-tmp-dir".into()));
    }
    Ok(())
}

pub(crate) fn validateOutput(args: &ParsedArguments, mask: Option<&str>) -> HtsResult<WriteArguments> {
    validateOutputMutex(args)?;
    let reducers = if let Some(raw) = args.get("num-reducers") {
        parseInt(&JStr::from_slice(&raw.encode_utf16().collect::<Vec<_>>())).map_err(|_|Failure(1,format!(
            "Argument num-reducers has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))?
    } else {
        0
    };
    bindOutput(args, mask, reducers, args.get("splitting-index-granularity"))
}

pub(crate) fn bindOutput(
    args: &ParsedArguments, mask: Option<&str>, reducers: i32, granularity: Option<&str>,
) -> HtsResult<WriteArguments> {
    Ok(WriteArguments {
        permissions: OutputPermissions::getUMask(mask).map_err(internal)?,
        useJdkDeflater: args.get("use-jdk-deflater") == Some("true"),
        reducers,
        granularity: splittingIndexGranularity(granularity)?,
        precedingRdds: 0,
    })
}

// The stream writer owns its sinks until finish. Keep each partition's
// two small index fragments independent from the streaming BAM output.
struct Fragment<'a>(&'a RefCell<Vec<u8>>);
impl Write for Fragment<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0.borrow_mut().extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> { Ok(()) }
}

struct Partitions<'a> {
    input: Option<GATKSparkTool<'a>>,
    sorted: PartitionRecords<'a>,
    sizes: std::vec::IntoIter<usize>,
}

enum PartitionRecords<'a> {
    Owned(std::vec::IntoIter<SAMRecord>),
    Borrowed(std::slice::Iter<'a, SAMRecord>),
    Ordered(std::vec::IntoIter<&'a SAMRecord>),
}

// Tools that need a reducer count before running an action must also
// use the same physical input length when writing the transformed RDD.
#[derive(Clone, Copy)]
pub(crate) struct MeasuredInput<'a> {
    input: &'a HtsPath,
    length: u64,
    pub(crate) reducers: usize,
}

impl<'a> MeasuredInput<'a> {
    pub(crate) fn new(input: &'a HtsPath, settings: WriteArguments) -> HtsResult<Self> {
        let length = input.toPath().map_err(user)?.metadata().map_err(user)?.len();
        // BucketUtils.dirSize uses the encoded URI string as a Hadoop
        // path. Explicit reducer counts skip this filesystem lookup.
        let size = if settings.reducers == 0 && input.getURIString().contains('%') {
            let literal = ReadsSparkSource::hadoopLocalPath(input.getURIString());
            literal.metadata().map_err(|err| {
                let raw = input.getRawInputString();
                let reason = if err.kind() == std::io::ErrorKind::NotFound {
                    format!("File file:{} does not exist", literal.display())
                } else {
                    err.to_string()
                };
                user(format!("Failed to determine total input size of {raw}\n Caused by:{reason}"))
            })?.len()
        } else {
            length
        };
        Ok(Self { input, length, reducers: settings.getRecommendedNumReducers(size) })
    }

    pub(crate) fn hasSplittingIndex(&self) -> HtsResult<bool> {
        Ok(suffix(self.input.toPath().map_err(user)?, ".sbi").is_file())
    }
}

enum Input<'a> {
    // ReadsPipelineSpark has already merged the input splits into one
    // sorted RDD partition. HC consumes these records after writing.
    Recalibrated(&'a [SAMRecord]),
    Original(GATKSparkTool<'a>),
    Prepared(Vec<SAMRecord>, Vec<usize>, Option<MeasuredInput<'a>>),
    // ReadsSparkSink's overload without explicit index booleans writes
    // both indexes when permitted by the output format and sort order.
    LazySingle(Box<dyn FnOnce() -> HtsResult<Vec<SAMRecord>> + 'a>),
}
impl Partitions<'_> {
    fn nextPartition(
        &mut self,
        header: &Arc<SAMFileHeader>,
        mut write: impl FnMut(SAMRecord) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut publish = |mut read: SAMRecord| {
            read.setHeaderStrict(header.clone()).map_err(internal)?;
            write(read)
        };
        let size = self.sizes.next().ok_or("Missing read partition")?;
        if let Some(ctx) = self.input.take() {
            return ctx.reads.ok_or("Missing reads")?.forEachOwnedRead(
                ctx.filters,
                ctx.intervals.as_deref(),
                ctx.unmapped,
                publish,
            );
        }
        match &mut self.sorted {
            PartitionRecords::Owned(records) => {
                for read in records.by_ref().take(size) {
                    publish(read)?;
                }
            }
            PartitionRecords::Borrowed(records) => {
                // The encoder owns its input and may replace the header.
                // Clone one record at a time, retaining the shared buffers.
                for read in records.by_ref().take(size) {
                    publish(read.clone())?;
                }
            }
            PartitionRecords::Ordered(records) => {
                for read in records.by_ref().take(size) {
                    publish(read.clone())?;
                }
            }
        }
        Ok(())
    }
}

pub(crate) struct ReadsSparkSink;
impl ReadsSparkSink {
    fn sortByQueryName<T: std::borrow::Borrow<SAMRecord>>(
        records: &mut [T], reducers: usize, rddId: u32,
    ) -> HtsResult<Vec<usize>> {
        let comparator = SAMRecordQueryNameComparator::new();
        sortUsingElementsAsKeys(records, reducers, rddId, |a, b| {
            comparator
                .compare(a.borrow(), b.borrow())
                .map(|i| i.cmp(&0))
                .map_err(internal)
        })
    }

    pub(crate) fn sortSamRecordsToMatchHeader(
        records: &mut [SAMRecord],
        header: &SAMFileHeader,
        reducers: usize,
        rddId: u32,
    ) -> HtsResult<Vec<usize>> {
        match header.getSortOrder() {
            SortOrder::coordinate => {
                let comparator = HeaderlessSAMRecordCoordinateComparator { header };
                sortUsingElementsAsKeys(records, reducers, rddId, |a, b| {
                    Ok(comparator.compare(a, b))
                })
            }
            SortOrder::queryname => Self::sortByQueryName(records, reducers, rddId),
            SortOrder::duplicate => Err(user(
                "The sort order \"duplicate\" is not supported in Spark.",
            )),
            _ => Ok(vec![records.len()]),
        }
    }

    fn records<'a>(
        ctx: GATKSparkTool<'a>,
        header: &SAMFileHeader,
        sort: bool,
        reducers: usize,
        hasSbi: bool,
        precedingRdds: u32,
    ) -> HtsResult<Partitions<'a>> {
        if !sort {
            return Ok(Partitions {
                input: Some(ctx),
                sorted: PartitionRecords::Owned(Vec::new().into_iter()),
                sizes: vec![0].into_iter(),
            });
        }
        let reads = ctx.reads.ok_or("Missing reads")?;
        // The RangePartitioner seed uses the key RDD id, allocated by the
        // original GATK 4.7.0.0 standalone Spark/Disq BAM pipeline. An SBI
        // skips the two BGZF discovery RDDs. Grouped inputs add four RDDs
        // in SparkUtils.putReadsWithTheSameNameInTheSamePartition.
        // A partition-scoped read transformation adds its own mapPartitions
        // RDD before the sort, changing the sampling seed.
        let rddId = 15 - 2 * u32::from(hasSbi)
            + 4 * u32::from(reads.readNameGrouped)
            + u32::from(reads.transform.is_some())
            + precedingRdds;
        let mut records = Vec::new();
        reads.forEachOwnedRead(
            ctx.filters,
            ctx.intervals.as_deref(),
            ctx.unmapped,
            |read| {
                records.push(read);
                Ok(())
            },
        )?;
        let sizes = Self::sortSamRecordsToMatchHeader(&mut records, header, reducers, rddId)?;
        Ok(Partitions {
            input: None,
            sorted: PartitionRecords::Owned(records.into_iter()),
            sizes: sizes.into_iter(),
        })
    }

    fn writeSharded(
        mut reads: Partitions,
        header: Arc<SAMFileHeader>,
        path: &Path,
        permissions: OutputPermissions,
    ) -> HtsResult<()> {
        for i in 0..reads.sizes.len() {
            let part = path.join(format!("part-r-{i:05}.bam"));
            let mut stream = BlockCompressedOutputStream::new(
                permissions.createNew(&part).map_err(user)?,
                Some(&part),
            )
            .map_err(internal)?;
            BAMFileWriter::writeBinaryHeader(
                &mut BinaryCodec::fromOutputStream(&mut stream),
                &header,
            )
            .map_err(internal)?;
            let mut codec = BAMRecordCodec::new(header.clone());
            let order = header.getSortOrder();
            let mut checker = SAMSortOrderChecker::<SAMRecord>::new(order);
            let result=reads.nextPartition(&header, |mut read| {
                codec.encodeTo(&mut read, &mut stream).map_err(internal)?;
                if !checker.isSorted(read).map_err(internal)? {
                    let current=checker.getPreviousRecord().ok_or("Missing out-of-order read")?;
                    let key=checker.getSortKey(current).map_err(internal)?.unwrap_or_else(||"null".into());
                    return Err(Failure(3,format!("java.lang.IllegalArgumentException: Alignments added out of order in SAMFileWriterImpl.addAlignment for null. Sort order is {order}. Offending records are at [{key}] and [{key}]")));
                }
                Ok(())
            });
            if let Err(err) = result {
                drop(stream);
                let _ = fs::remove_file(&part);
                return Err(err);
            }
            stream.close().map_err(internal)?;
        }
        permissions.createNew(path.join("_SUCCESS")).map_err(user)?;
        Ok(())
    }

    fn writeSam(
        mut reads: Partitions, header: Arc<SAMFileHeader>, part: &Path,
        permissions: OutputPermissions,
    ) -> HtsResult<()> {
        let mut output =
            BufWriter::with_capacity(
                128 * 1024,
                permissions.createNew(part).map_err(user)?,
            );
        SAMTextHeaderCodec::new()
            .encodeWithVersion(&mut output, &header, true)
            .map_err(internal)?;
        for _ in 0..reads.sizes.len() {
            reads.nextPartition(&header, |read| {
                writeln!(output, "{}", read.getSAMString().map_err(internal)?).map_err(internal)
            })?;
        }
        output.flush().map_err(internal)
    }

    fn writeBam(
        mut reads: Partitions,
        header: Arc<SAMFileHeader>,
        part: &Path,
        bai: bool,
        sbi: bool,
        granularity: i64,
        permissions: OutputPermissions,
        splits: Option<(u64, usize)>,
    ) -> HtsResult<()> {
        let mut file = permissions.createNew(part).map_err(user)?;
        BAMFileWriter::writeHeader(&mut file, &header).map_err(internal)?;
        let mut length = file.metadata().map_err(internal)?.len() as i64;
        // Disq merges BAI fragments even when there is only one partition.
        // BAMStreamWriter leaves empty linear bins at -1. The merger fills
        // those holes from the preceding virtual offset, starting at zero.
        let mut baiOut = if bai {
            Some(BufWriter::new(
                permissions.createNew(suffix(part, ".bai")).map_err(user)?,
            ))
        } else {
            None
        };
        let mut sbiOut = if sbi {
            Some(BufWriter::new(
                permissions.createNew(suffix(part, ".sbi")).map_err(user)?,
            ))
        } else {
            None
        };
        let mut baiMerger = baiOut
            .as_mut()
            .map(|out| BAMIndexMerger::new(out, length))
            .transpose()
            .map_err(internal)?;
        let mut sbiMerger = sbiOut
            .as_mut()
            .map(|out| SBIIndexMerger::new(out, length))
            .transpose()
            .map_err(internal)?;
        let mut merge = |baiFragment: Vec<u8>, sbiFragment: Vec<u8>| -> HtsResult<()> {
            let next = file.metadata().map_err(internal)?.len() as i64;
            if let Some(merger) = baiMerger.as_mut() {
                let index = BAMIndexMerger::openIndex(
                    SeekableMemoryStream::new(baiFragment, None),
                    header.getSequenceDictionary(),
                )
                .map_err(internal)?;
                merger
                    .processIndex(&index, next - length)
                    .map_err(internal)?;
            }
            if let Some(merger) = sbiMerger.as_mut() {
                let index = SBIIndex::loadFrom(sbiFragment.as_slice()).map_err(internal)?;
                merger
                    .processIndex(&index, next - length)
                    .map_err(internal)?;
            }
            length = next;
            Ok(())
        };
        if let Some((size, count)) = splits {
            // Disq starts a new fragment at the first record whose BGZF
            // block starts in the next split. Filtering may leave gaps.
            let ctx = reads.input.take().ok_or("Missing Spark read stream")?;
            let mut input = ctx.reads.ok_or("Missing reads")?;
            input.includeFileSource()?;
            let baiBytes = RefCell::new(Vec::new());
            let sbiBytes = RefCell::new(Vec::new());
            let start = || {
                BAMStreamWriter::new(
                    &file,
                    bai.then(|| Box::new(Fragment(&baiBytes)) as Box<dyn Write + '_>),
                    sbi.then(|| Box::new(Fragment(&sbiBytes)) as Box<dyn Write + '_>),
                    granularity,
                    header.clone(),
                ).map_err(internal)
            };
            let mut writer = Some(start()?);
            let mut current = 0;
            let mut advance = |target: usize, read: Option<SAMRecord>| -> HtsResult<()> {
                if target < current {
                    return Err(Failure(69, "Out-of-order BAM input splits".into()));
                }
                while current < target {
                    writer.take().ok_or("Missing BAM writer")?.finish(false).map_err(internal)?;
                    merge(baiBytes.take(), sbiBytes.take())?;
                    current += 1;
                    if current < count { writer = Some(start()?); }
                }
                if let Some(mut record) = read {
                    record.setHeaderStrict(header.clone()).map_err(internal)?;
                    writer.as_mut().ok_or("Missing BAM writer")?
                        .writeOwnedAlignment(record).map_err(internal)?;
                }
                Ok(())
            };
            input.forEachOwnedRead(ctx.filters, ctx.intervals.as_deref(), ctx.unmapped, |record| {
                let target = ReadsSparkSource::bamPartitionIndex(&record, size, count)?;
                advance(target, Some(record))
            })?;
            advance(count, None)?;
        } else {
            for _ in 0..reads.sizes.len() {
                let mut baiFragment = Vec::new();
                let mut sbiFragment = Vec::new();
                let mut writer = BAMStreamWriter::new(
                    &file,
                    bai.then(|| Box::new(&mut baiFragment) as Box<dyn Write + '_>),
                    sbi.then(|| Box::new(&mut sbiFragment) as Box<dyn Write + '_>),
                    granularity,
                    header.clone(),
                )
                .map_err(internal)?;
                reads.nextPartition(&header, |read| {
                    writer.writeOwnedAlignment(read).map_err(internal)
                })?;
                writer.finish(false).map_err(internal)?;
                merge(baiFragment, sbiFragment)?;
            }
        }
        file.write_all(&BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK)
            .map_err(internal)?;
        length += BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK.len() as i64;
        if let Some(mut merger) = baiMerger.take() {
            merger.finish(length).map_err(internal)?;
        }
        if let Some(mut merger) = sbiMerger.take() {
            merger.finish(length).map_err(internal)?;
        }
        drop((baiMerger, sbiMerger));
        for mut out in [baiOut, sbiOut].into_iter().flatten() {
            out.flush().map_err(internal)?;
        }
        Ok(())
    }

    pub(crate) fn writeReads(
        ctx: GATKSparkTool,
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        sort: bool,
        settings: WriteArguments,
    ) -> HtsResult<()> {
        Self::write(
            Input::Original(ctx),
            args,
            header,
            sort,
            settings,
            args.get("output").ok_or("Missing output")?,
        )
    }

    pub(crate) fn writeRecalibratedReads(
        records: &[SAMRecord],
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        settings: WriteArguments,
        output: &str,
    ) -> HtsResult<()> {
        Self::write(Input::Recalibrated(records), args, header, false, settings, output)
    }

    fn sortRecalibratedReads<'a>(
        records: &'a [SAMRecord],
        header: &SAMFileHeader,
    ) -> HtsResult<PartitionRecords<'a>> {
        // The pipeline uses GATKRead flags and skips unpaired mate fields.
        // A BAM sink orders raw SAM fields instead. Sort only references when
        // a tie breaks differently, keeping the caller's input untouched.
        let sorted = match header.getSortOrder() {
            SortOrder::coordinate => {
                let comparator = HeaderlessSAMRecordCoordinateComparator { header };
                if records.windows(2).any(|pair| comparator.compare(&pair[0], &pair[1]).is_gt()) {
                    let mut order: Vec<_> = records.iter().collect();
                    order.sort_by(|a, b| comparator.compare(a, b));
                    PartitionRecords::Ordered(order.into_iter())
                } else {
                    PartitionRecords::Borrowed(records.iter())
                }
            }
            SortOrder::queryname => {
                let mut order: Vec<_> = records.iter().collect();
                Self::sortByQueryName(&mut order, 1, 0)?;
                PartitionRecords::Ordered(order.into_iter())
            }
            SortOrder::duplicate => return Err(user(
                "The sort order \"duplicate\" is not supported in Spark.",
            )),
            _ => PartitionRecords::Borrowed(records.iter()),
        };
        Ok(sorted)
    }

    pub(crate) fn writePreparedReads(
        records: Vec<SAMRecord>,
        sizes: Vec<usize>,
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        settings: WriteArguments,
        output: &str,
    ) -> HtsResult<()> {
        Self::writePreparedReadsWithInput(records, sizes, args, header, settings, output, None)
    }

    pub(crate) fn writePreparedReadsWithInput(
        records: Vec<SAMRecord>,
        sizes: Vec<usize>,
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        settings: WriteArguments,
        output: &str,
        measured: Option<MeasuredInput<'_>>,
    ) -> HtsResult<()> {
        if sizes.is_empty() || sizes.iter().sum::<usize>() != records.len() {
            return Err(Failure(3, "Invalid local Spark partition size.".into()));
        }
        Self::write(
            Input::Prepared(records, sizes, measured),
            args,
            header,
            false,
            settings,
            output,
        )
    }

    pub(crate) fn writeLazySinglePartition(
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        settings: WriteArguments,
        output: &str,
        records: impl FnOnce() -> HtsResult<Vec<SAMRecord>>,
    ) -> HtsResult<()> {
        Self::write(Input::LazySingle(Box::new(records)), args, header, false, settings, output)
    }

    fn validateCRAMVersion(args: &ParsedArguments) -> HtsResult<()> {
        let supplied = args.get("output-cram-version");
        if supplied == Some("null") {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into()));
        }
        let config = crate::config_factory_native::getGATKConfig();
        let version = supplied.or_else(|| config.as_ref().map(|c| c.outputCramVersion())).unwrap_or("3.1");
        match version.trim_matches(|c| c <= ' ') {
            "3.1" => Ok(()),
            "3.0" => Err(user("CRAM 3.0 output is not supported by GATK Spark tools.\nThe Spark CRAM writer can only produce CRAM 3.1, but '3.0' was requested via --output-cram-version.\nTo write CRAM 3.0, use the equivalent non-Spark tool (e.g. PrintReads instead of PrintReadsSpark); otherwise omit --output-cram-version (or set it to 3.1) to write CRAM 3.1.")),
            _ => Err(user(format!(
                "Bad input: Unsupported CRAM version '{version}'. Supported values are '3.0' and '3.1'."
            ))),
        }
    }

    fn write(
        source: Input,
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        sort: bool,
        settings: WriteArguments,
        output: &str,
    ) -> HtsResult<()> {
        let automaticIndexes = matches!(&source, Input::LazySingle(_));
        // BwaSpark calls ReadsSparkSink directly with a null reference.
        // Other tools enter through GATKSparkTool.writeReads, which checks
        // the raw, case-sensitive suffix before the sink opens the path.
        if !automaticIndexes && output.ends_with(".cram") {
            Self::validateCRAMVersion(args)?;
        }
        let destination = HtsPath::new(output).map_err(user)?;
        let path = destination.toPath().map_err(user)?;
        let format = if args.get("sharded-output") == Some("true") {
            ReadsWriteFormat::SHARDED
        } else {
            ReadsWriteFormat::SINGLE
        };
        if destination.isCram() || path.extension().is_some_and(|ext| ext.eq_ignore_ascii_case("cram")) {
            let raw = args.get("reference")
                .filter(|raw| !automaticIndexes && *raw != "null")
                .ok_or_else(|| user("A reference is required for CRAM input"))?;
            let reference = HtsPath::new(raw).map_err(user)?;
            if crate::reference_two_bit_spark_source::ReferenceTwoBitSparkSource::isTwoBit(&reference) {
                return Err(user("A 2bit file cannot be used as a CRAM file reference"));
            }
            if !reference.toPath().map_err(user)?.exists() {
                return Err(user(format!("The specified fasta file ({raw}) does not exist.")));
            }
            // Sharded output is a directory of explicitly named BAM files.
            // Never write BAM bytes to a CRAM file, including URI aliases.
            if format == ReadsWriteFormat::SINGLE {
                return Err(Failure(69, "CRAM 3.1 Spark output is unavailable.".into()));
            }
        }
        let mut splits = None;
        let mut traversal = Ok(());
        let singleReducer = match &source {
            Input::Recalibrated(_) => true,
            Input::Prepared(_, sizes, Some(measured)) => {
                measured.reducers == 1 && sizes.len() == 1
            }
            _ => false,
        };
        let (reducers, hasSplittingIndex) = if singleReducer {
            // ReadsPipelineSpark and single-reducer MarkDuplicatesSpark have
            // already merged the input splits in their coordinate sort.
            (1, false)
        } else {
            let spec;
            let measured = match &source {
                Input::Prepared(_, _, Some(measured)) => *measured,
                _ => {
                    spec = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
                    if let Input::Original(ctx) = &source {
                        spec.toPath().map_err(user)?;
                        let reads = ctx.reads.as_ref().ok_or("Missing reads")?;
                        // Path errors occur while constructing the RDD. A missing
                        // index is reported later, when the RDD is materialized.
                        traversal = match reads.checkIntervalIndex(args, ctx.intervals.as_deref()) {
                            Err(failure) if failure.0 == 2 => return Err(failure),
                            result => result,
                        };
                    }
                    MeasuredInput::new(&spec, settings)?
                }
            };
            let MeasuredInput { input, length, reducers } = measured;
            if sort && reducers > 1 && !input.isBam() {
                return Err(Failure(
                    69,
                    "Range partitioning requires a local BAM input.".into(),
                ));
            }
            let split = bamPartitionSplitSize(args)?;
            let (size, count) = ReadsSparkSource::bamPartitionLayout(
                length, split, args.get("use-nio") == Some("true"),
            );
            let hasSbi = matches!(&source, Input::Original(_))
                && (count > 1 || sort && reducers > 1)
                && measured.hasSplittingIndex()?;
            if let Input::Original(ctx) = &source {
                let reads = ctx.reads.as_ref().ok_or("Missing reads")?;
                if count > 1 && traversal.is_ok() {
                    if !input.isBam() || reads.readNameGrouped || hasSbi || sort && reducers > 1
                        || !sort && format == ReadsWriteFormat::SHARDED
                    {
                        return Err(Failure(69, "Unsupported Spark read partition layout.".into()));
                    }
                    // A single sort reducer consumes all incoming partitions.
                    // SAM concatenation is independent of fragment boundaries.
                    if !sort { splits = Some((size, count)); }
                }
            } else if count > 1 {
                return Err(Failure(69, "Preprocessed Spark read output requires one input partition.".into()));
            }
            (reducers, sort && reducers > 1 && hasSbi)
        };
        // BucketUtils.makeFilePathAbsolute normalizes trailing separators
        // for local File paths. Disq uses a case-sensitive SAM suffix and
        // defaults to BAM for other single-file outputs.
        let name = if output.starts_with("file:") { output } else { output.trim_end_matches('/') };
        let sam = format == ReadsWriteFormat::SINGLE && name.ends_with(".sam");
        if !sam && !cfg!(feature = "gkl-bgzf") {
            return Err(Failure(
                69,
                "Spark BAM output requires the GKL BGZF encoder.".into(),
            ));
        }
        // With one reducer the transformed RDD is evaluated by the write
        // stage itself. With range sampling evaluation precedes staging.
        let duringWrite = traversal.is_err() && (!sort || reducers == 1)
            || automaticIndexes || sort
            && reducers == 1
            && matches!(&source,Input::Original(ctx) if ctx.reads.as_ref().is_some_and(|reads| reads.transform.is_some()));
        let prepare = || -> HtsResult<_> {
            // Range sampling visits the input before Spark stages the output.
            // Otherwise the first action is the write, after directory creation.
            traversal?;
            Ok(match source {
                Input::Recalibrated(records) => Partitions {
                    input: None,
                    sizes: vec![records.len()].into_iter(),
                    sorted: Self::sortRecalibratedReads(records, &header)?,
                },
                Input::LazySingle(materialize) => {
                    let records = materialize()?;
                    Partitions {
                        input: None,
                        sizes: vec![records.len()].into_iter(),
                        sorted: PartitionRecords::Owned(records.into_iter()),
                    }
                }
                Input::Prepared(records, sizes, _) => Partitions {
                    input: None,
                    sizes: sizes.into_iter(),
                    sorted: PartitionRecords::Owned(records.into_iter()),
                },
                Input::Original(ctx) => Self::records(
                    ctx,
                    &header,
                    sort,
                    reducers,
                    hasSplittingIndex,
                    settings.precedingRdds,
                )?,
            })
        };
        let (ready, deferred) = if duringWrite {
            (None, Some(prepare))
        } else {
            (Some(prepare()?), None)
        };
        let materialize = || match ready {
            Some(reads) => Ok(reads),
            None => deferred.expect("deferred Spark transform")(),
        };
        let permissions = settings.permissions;
        if let Some(parent) = path.parent() {
            permissions.mkdirs(parent).map_err(user)?;
        }
        if format == ReadsWriteFormat::SHARDED {
            permissions.mkdir(path).map_err(user)?;
            let reads = materialize()?;
            return crate::gkl_bgzf::with_compression(
                crate::gkl_bgzf::Level::Launcher,
                settings.useJdkDeflater,
                || Self::writeSharded(reads, header, path, permissions),
            );
        }
        let parts = if let Some(custom) = args.get("output-shard-tmp-dir").filter(|dir| *dir != "null") {
            HtsPath::new(custom)
                .map_err(user)?
                .toPath()
                .map_err(user)?
                .to_owned()
        } else {
            suffix(path, ".parts")
        };
        if let Some(parent) = parts.parent() {
            permissions.mkdirs(parent).map_err(user)?;
        }
        permissions.mkdir(&parts).map_err(user)?;
        let reads = materialize()?;
        let part = parts.join("part-00000");
        // GATKSparkTool initializes both booleans from createOutputBamIndex.
        let defaultIndex = automaticIndexes || (!sam
            && crate::config_factory_native::getGATKConfig().is_none_or(|c| c.createOutputBamIndex()));
        let writeIndex = |key: &str| automaticIndexes
            || args.get(key).map_or(defaultIndex, |raw| raw != "false");
        let bai = !sam && header.getSortOrder() == SortOrder::coordinate
            && writeIndex("create-output-bam-index");
        let sbi = !sam && writeIndex("create-output-bam-splitting-index");
        let result = if sam {
            Self::writeSam(reads, header, &part, permissions)
        } else {
            crate::gkl_bgzf::with_compression(
                crate::gkl_bgzf::Level::Launcher,
                settings.useJdkDeflater,
                || Self::writeBam(reads, header, &part, bai, sbi, settings.granularity, permissions, splits),
            )
        };
        for (write, ext) in [(true, ""), (bai, ".bai"), (sbi, ".sbi")] {
            if write {
                let fragment = suffix(&part, ext);
                if result.is_err() {
                    let _ = fs::remove_file(fragment);
                } else {
                    fs::rename(fragment, suffix(path, ext)).map_err(user)?;
                }
            }
        }
        fs::remove_dir(parts).map_err(user)?;
        result
    }
}

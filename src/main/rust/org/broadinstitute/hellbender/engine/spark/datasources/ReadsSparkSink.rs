//! Local SAM/BAM output for single-split tools and partition-aware writers.
#![allow(non_snake_case)]
use crate::{
    non_checksum_local_file_system::OutputPermissions,
    failure::{Failure, HtsResult},
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    headerless_sam_record_coordinate_comparator::HeaderlessSAMRecordCoordinateComparator,
    read_walker_native::read_filter::ReadFilter,
    reads_spark_source::{IndexedBamSplits, ReadsSparkSource},
    reads_write_format::ReadsWriteFormat,
    spark_utils::sortUsingPartitionedElementsAsKeys,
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

fn internal(e: impl Display) -> Failure {
    Failure(3, e.to_string())
}
fn suffix(path: &Path, ext: &str) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(ext);
    PathBuf::from(name)
}

pub(crate) fn splittingIndexGranularity(args: &ParsedArguments) -> HtsResult<i64> {
    let Some(raw) = args.get("splitting-index-granularity") else {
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
    permissions: OutputPermissions,
    useJdkDeflater: bool,
    granularity: i64,
    reducers: i32,
    useBamPartitions: bool,
    pub(crate) precedingRdds: u32,
}

/// A real upstream RDD assembled outside GATKSparkTool's inherited -I inputs.
/// Its caller has already preserved and sorted the physical partition stream.
/// The default ReadsSparkSink overload enables both BAM indexes.
#[derive(Clone, Copy)]
pub(crate) struct PreparedReadSource {
    pub(crate) reducers: usize,
}
impl WriteArguments {
    // Only tools handing us the original read stream can use its file offsets.
    pub(crate) fn withBamPartitions(mut self) -> Self {
        self.useBamPartitions = true;
        self
    }

    pub(crate) fn getRecommendedNumReducers(&self, length: u64) -> usize {
        if self.reducers == 0 {
            1 + (length / (10 * 1024 * 1024)) as usize
        } else {
            self.reducers.max(1) as usize
        }
    }
}

pub(crate) fn takeUMask<'a>(properties: &mut Vec<(&'a str, &'a str)>) -> HtsResult<Option<&'a str>> {
    Ok(properties.iter().position(|(key, _)| *key == OutputPermissions::PROPERTY)
        .map(|i| properties.remove(i).1))
}

/// Settings for the local Hadoop writer. Both the command driver and BWA
/// use this path, including when only index or partition files are created.
pub(crate) fn validateOutput(args: &ParsedArguments, mask: Option<&str>) -> HtsResult<WriteArguments> {
    let mut settings = validateArguments(args)?;
    settings.permissions = OutputPermissions::getUMask(mask).map_err(internal)?;
    settings.useJdkDeflater = args.get("use-jdk-deflater") == Some("true");
    Ok(settings)
}

pub(crate) fn validateShardOptions(args: &ParsedArguments) -> HtsResult<()> {
    if args.has("sharded-output") && args.has("output-shard-tmp-dir") {
        return Err(Failure(1,"Argument 'sharded-output' cannot be used in conjunction with argument(s) output-shard-tmp-dir".into()));
    }
    Ok(())
}

pub(crate) fn validateArguments(args: &ParsedArguments) -> HtsResult<WriteArguments> {
    validateShardOptions(args)?;
    let reducers = if let Some(raw) = args.get("num-reducers") {
        parseInt(&JStr::from_slice(&raw.encode_utf16().collect::<Vec<_>>())).map_err(|_|Failure(1,format!(
            "Argument num-reducers has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))?
    } else {
        0
    };
    Ok(WriteArguments {
        permissions: OutputPermissions::PROCESS,
        useJdkDeflater: false,
        reducers,
        granularity: splittingIndexGranularity(args)?,
        useBamPartitions: false,
        precedingRdds: 0,
    })
}

struct BamPartitions {
    split: u64,
    count: usize,
    length: u64,
    index: Option<PathBuf>,
}

impl BamPartitions {
    fn visit(
        self,
        ctx: GATKSparkTool,
        mut accept: impl FnMut(usize, SAMRecord) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut reads = ctx.reads.ok_or("Missing reads")?;
        reads.includeFileSource()?;
        let mut index = self.index.as_deref()
            .map(|path| IndexedBamSplits::open(path, self.length, self.split, self.count))
            .transpose()?;
        let mut owner = |read: &SAMRecord| match index.as_mut() {
            Some(index) => index.partition(read),
            None => ReadsSparkSource::bamPartitionIndex(read, self.split, self.count),
        };
        let mut previous = 0;
        let mut publish = |partition: usize, mut read: SAMRecord| {
            if partition < previous || partition >= self.count {
                return Err(Failure(69, "Non-monotonic BAM split order.".into()));
            }
            previous = partition;
            // Virtual offsets identify the input split only. The output
            // writer creates new spans relative to each fragment.
            read.setFileSource(None);
            accept(partition, read)
        };
        let Some(mut groups) = reads.fixPartitionsIfQueryGrouped() else {
            return reads.forEachOwnedRead(
                ctx.filters, ctx.intervals.as_deref(), ctx.unmapped,
                |read| publish(owner(&read)?, read),
            );
        };
        // Disq moves a leading read-name group before GATK applies its
        // filters, even if the first read in the group is later removed.
        let mut transform = reads.transform.take();
        let header = reads.sharedHeader();
        let mut filters = ctx.filters;
        let mut filter = ReadFilter::fromList(&mut filters, header.getSequenceDictionary())?;
        reads.forEachOwnedRead(Vec::new(), ctx.intervals.as_deref(), ctx.unmapped, |mut read| {
            let p = groups.putReadsWithTheSameNameInTheSamePartition(owner(&read)?, read.getReadName());
            if !filter.test(&read)? {
                return Ok(());
            }
            if let Some(map) = transform.as_mut() {
                map(&mut read)?;
            }
            publish(p, read)
        })
    }
}

struct Partitions<'a> {
    physical: Option<BamPartitions>,
    input: Option<GATKSparkTool<'a>>,
    sorted: std::vec::IntoIter<SAMRecord>,
    sizes: std::vec::IntoIter<usize>,
}

enum Input<'a> {
    Original(GATKSparkTool<'a>),
    Prepared(Vec<SAMRecord>, Vec<usize>),
    // The caller has preserved physical splits through sampling and sorting.
    Repartitioned(Vec<SAMRecord>, Vec<usize>),
    // ReadsSparkSink's overload without explicit index booleans writes
    // both indexes when permitted by the output format and sort order.
    LazyPartitions(Box<dyn FnOnce() -> HtsResult<(Vec<SAMRecord>, Vec<usize>)> + 'a>),
    // Range sampling is a separate action before the writer creates its
    // staging directory; evaluating the final source belongs to the write.
    CustomPartitions(
        Box<dyn FnOnce() -> HtsResult<()> + 'a>,
        Box<dyn FnOnce() -> HtsResult<(Vec<SAMRecord>, Vec<usize>)> + 'a>,
    ),
}
impl Partitions<'_> {
    fn forEachPartition<W>(
        &mut self,
        header: &Arc<SAMFileHeader>,
        mut open: impl FnMut(usize) -> HtsResult<W>,
        mut write: impl FnMut(&mut W, SAMRecord) -> HtsResult<()>,
        mut finish: impl FnMut(W) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let Some(physical) = self.physical.take() else {
            for i in 0..self.sizes.len() {
                let mut output = open(i)?;
                self.nextPartition(header, |read| write(&mut output, read))?;
                finish(output)?;
            }
            return Ok(());
        };
        // The split owner never moves backwards. Stream each alignment
        // directly into its fragment and close even the empty splits that
        // a sparse SBI may skip. Only a single writer is live at a time.
        let count = physical.count;
        let ctx = self.input.take().ok_or("Missing reads")?;
        let mut current = 0;
        let mut output = Some(open(0)?);
        physical.visit(ctx, |partition, mut read| {
            while current < partition {
                finish(output.take().ok_or("Missing BAM fragment")?)?;
                current += 1;
                output = Some(open(current)?);
            }
            read.setHeaderStrict(header.clone()).map_err(internal)?;
            write(output.as_mut().ok_or("Missing BAM fragment")?, read)
        })?;
        finish(output.ok_or("Missing BAM fragment")?)?;
        for i in current + 1..count {
            finish(open(i)?)?;
        }
        Ok(())
    }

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
        for read in self.sorted.by_ref().take(size) {
            publish(read)?;
        }
        Ok(())
    }
}

// An index sink is shared by successive, non-overlapping writers. The
// merger takes the completed bytes only after the writer has been consumed.
#[derive(Default)]
struct IndexFragment(RefCell<Vec<u8>>);

impl Write for &IndexFragment {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        self.0.borrow_mut().write(data)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

pub(crate) struct ReadsSparkSink;
impl ReadsSparkSink {
    pub(crate) fn sortSamRecordsToMatchHeader(
        records: &mut [SAMRecord],
        header: &SAMFileHeader,
        reducers: usize,
        rddId: u32,
    ) -> HtsResult<Vec<usize>> {
        let len = records.len();
        Self::sortPartitionedReads(records, &[len], header, reducers, rddId)
    }

    pub(crate) fn sortPartitionedReads(
        records: &mut [SAMRecord],
        partitions: &[usize],
        header: &SAMFileHeader,
        reducers: usize,
        rddId: u32,
    ) -> HtsResult<Vec<usize>> {
        match header.getSortOrder() {
            SortOrder::coordinate => {
                let comparator = HeaderlessSAMRecordCoordinateComparator { header };
                sortUsingPartitionedElementsAsKeys(records, partitions, reducers, rddId, |a, b| {
                    Ok(comparator.compare(a, b))
                })
            }
            SortOrder::queryname => {
                let comparator = SAMRecordQueryNameComparator::new();
                sortUsingPartitionedElementsAsKeys(records, partitions, reducers, rddId, |a, b| {
                    comparator
                        .compare(a, b)
                        .map(|i| i.cmp(&0))
                        .map_err(internal)
                })
            }
            SortOrder::duplicate => Err(user(
                "The sort order \"duplicate\" is not supported in Spark.",
            )),
            _ => Ok(partitions.to_vec()),
        }
    }

    fn records<'a>(
        ctx: GATKSparkTool<'a>,
        header: &SAMFileHeader,
        sort: bool,
        reducers: usize,
        hasSbi: bool,
        precedingRdds: u32,
        physical: Option<BamPartitions>,
    ) -> HtsResult<Partitions<'a>> {
        if !sort {
            return Ok(Partitions {
                physical,
                input: Some(ctx),
                sorted: Vec::new().into_iter(),
                sizes: vec![0].into_iter(),
            });
        }
        let reads = ctx.reads.as_ref().ok_or("Missing reads")?;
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
        let sizes = if let Some(plan) = physical {
            let mut inputSizes = vec![0; plan.count];
            plan.visit(ctx, |owner, read| {
                inputSizes[owner] += 1;
                records.push(read);
                Ok(())
            })?;
            Self::sortPartitionedReads(&mut records, &inputSizes, header, reducers, rddId)?
        } else {
            ctx.reads.ok_or("Missing reads")?.forEachOwnedRead(
                ctx.filters, ctx.intervals.as_deref(), ctx.unmapped,
                |read| {
                    records.push(read);
                    Ok(())
                },
            )?;
            Self::sortSamRecordsToMatchHeader(&mut records, header, reducers, rddId)?
        };
        Ok(Partitions {
            physical: None,
            input: None,
            sorted: records.into_iter(),
            sizes: sizes.into_iter(),
        })
    }

    fn writeSharded(
        permissions: OutputPermissions,
        mut reads: Partitions,
        header: Arc<SAMFileHeader>,
        path: &Path,
    ) -> HtsResult<()> {
        let order = header.getSortOrder();
        let mut active = None;
        let result = reads.forEachPartition(
            &header,
            |i| {
                active = None;
                let part = path.join(format!("part-r-{i:05}.bam"));
                let file = permissions.createNew(&part).map_err(user)?;
                active = Some(part);
                let mut stream = BlockCompressedOutputStream::new(file, active.as_deref())
                    .map_err(internal)?;
                BAMFileWriter::writeBinaryHeader(
                    &mut BinaryCodec::fromOutputStream(&mut stream),
                    &header,
                )
                .map_err(internal)?;
                let codec = BAMRecordCodec::new(header.clone());
                let checker = SAMSortOrderChecker::<SAMRecord>::new(order);
                Ok((stream, codec, checker))
            },
            |(stream, codec, checker), mut read| {
                codec.encodeTo(&mut read, stream).map_err(internal)?;
                if !checker.isSorted(read).map_err(internal)? {
                    let current = checker.getPreviousRecord().ok_or("Missing out-of-order read")?;
                    let key = checker.getSortKey(current).map_err(internal)?.unwrap_or_else(|| "null".into());
                    return Err(Failure(3,format!("java.lang.IllegalArgumentException: Alignments added out of order in SAMFileWriterImpl.addAlignment for null. Sort order is {order}. Offending records are at [{key}] and [{key}]")));
                }
                Ok(())
            },
            |(mut stream, _, _)| stream.close().map_err(internal),
        );
        if let Err(err) = result {
            if let Some(part) = active {
                let _ = fs::remove_file(part);
            }
            return Err(err);
        }
        permissions.createNew(path.join("_SUCCESS")).map_err(user)?;
        Ok(())
    }

    fn writeSam(permissions: OutputPermissions, mut reads: Partitions, header: Arc<SAMFileHeader>, part: &Path) -> HtsResult<()> {
        let mut output =
            BufWriter::with_capacity(128 * 1024, permissions.createNew(part).map_err(user)?);
        SAMTextHeaderCodec::new()
            .encodeWithVersion(&mut output, &header, true)
            .map_err(internal)?;
        reads.forEachPartition(
            &header,
            |_| Ok(()),
            |_, read| writeln!(output, "{}", read.getSAMString().map_err(internal)?).map_err(internal),
            |_| Ok(()),
        )?;
        output.flush().map_err(internal)
    }

    fn writeBam(
        permissions: OutputPermissions,
        mut reads: Partitions,
        header: Arc<SAMFileHeader>,
        part: &Path,
        bai: bool,
        sbi: bool,
        granularity: i64,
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
        let baiFragment = IndexFragment::default();
        let sbiFragment = IndexFragment::default();
        reads.forEachPartition(
            &header,
            |_| {
                BAMStreamWriter::new(
                    &file,
                    bai.then(|| Box::new(&baiFragment) as Box<dyn Write + '_>),
                    sbi.then(|| Box::new(&sbiFragment) as Box<dyn Write + '_>),
                    granularity,
                    header.clone(),
                )
                .map_err(internal)
            },
            |writer, read| writer.writeOwnedAlignment(read).map_err(internal),
            |writer| {
                writer.finish(false).map_err(internal)?;
                let next = file.metadata().map_err(internal)?.len() as i64;
                if let Some(merger) = baiMerger.as_mut() {
                    let index = BAMIndexMerger::openIndex(
                        SeekableMemoryStream::new(baiFragment.0.take(), None),
                        header.getSequenceDictionary(),
                    )
                    .map_err(internal)?;
                    merger
                        .processIndex(&index, next - length)
                        .map_err(internal)?;
                }
                if let Some(merger) = sbiMerger.as_mut() {
                    let index = SBIIndex::loadFrom(sbiFragment.0.take().as_slice()).map_err(internal)?;
                    merger
                        .processIndex(&index, next - length)
                        .map_err(internal)?;
                }
                length = next;
                Ok(())
            },
        )?;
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
            None,
        )
    }

    pub(crate) fn writePreparedReads(
        records: Vec<SAMRecord>,
        sizes: Vec<usize>,
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        settings: WriteArguments,
        output: &str,
    ) -> HtsResult<()> {
        Self::write(
            Input::Prepared(records, sizes),
            args,
            header,
            false,
            settings,
            output,
            None,
        )
    }

    pub(crate) fn writeRepartitionedReads(
        records: Vec<SAMRecord>,
        sizes: Vec<usize>,
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        settings: WriteArguments,
        output: &str,
    ) -> HtsResult<()> {
        Self::write(Input::Repartitioned(records, sizes), args, header, false, settings, output, None)
    }

    pub(crate) fn writeLazyPartitions(
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        settings: WriteArguments,
        output: &str,
        records: impl FnOnce() -> HtsResult<(Vec<SAMRecord>, Vec<usize>)>,
    ) -> HtsResult<()> {
        Self::write(Input::LazyPartitions(Box::new(records)), args, header, false, settings, output, None)
    }

    /// Write a caller-owned partitioned source without inventing an inherited
    /// input path or deriving reducer settings from an unrelated file.
    pub(crate) fn writePreparedSource(
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        settings: WriteArguments,
        output: &str,
        source: PreparedReadSource,
        sample: impl FnOnce() -> HtsResult<()>,
        records: impl FnOnce() -> HtsResult<(Vec<SAMRecord>, Vec<usize>)>,
    ) -> HtsResult<()> {
        Self::write(Input::CustomPartitions(Box::new(sample),Box::new(records)), args, header, false, settings, output, Some(source))
    }

    fn write(
        source: Input,
        args: &ParsedArguments,
        header: Arc<SAMFileHeader>,
        sort: bool,
        settings: WriteArguments,
        output: &str,
        prepared: Option<PreparedReadSource>,
    ) -> HtsResult<()> {
        if let Input::Prepared(records, sizes) | Input::Repartitioned(records, sizes) = &source {
            if sizes.is_empty() || sizes.iter().sum::<usize>() != records.len() {
                return Err(Failure(3, "Invalid local Spark partition size.".into()));
            }
        }
        let destination = HtsPath::new(output).map_err(user)?;
        let path = destination.toPath().map_err(user)?;
        if destination.isCram() {
            // This overload has no reference argument. An inherited -R must
            // not silently become a reference for a custom-source driver.
            if prepared.is_some() {
                return Err(user("A reference is required for CRAM input"));
            }
            if args.get("output-cram-version") == Some("3.0") {
                return Err(user("CRAM 3.0 output is not supported by GATK Spark tools.\nThe Spark CRAM writer can only produce CRAM 3.1, but '3.0' was requested via --output-cram-version.\nTo write CRAM 3.0, use the equivalent non-Spark tool (e.g. PrintReads instead of PrintReadsSpark); otherwise omit --output-cram-version (or set it to 3.1) to write CRAM 3.1."));
            }
            if !args.has("reference") {
                return Err(user("A reference is required for CRAM input"));
            }
            return Err(Failure(69, "CRAM 3.1 Spark output is unavailable.".into()));
        }
        let input = if prepared.is_none() {
            Some(HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?)
        } else { None };
        let inputPath = input.as_ref().map(|input| input.toPath().map_err(user)).transpose()?;
        let length = inputPath.map(|path|path.metadata().map(|m|m.len()).map_err(user)).transpose()?.unwrap_or(0);
        let reducers = prepared.map_or_else(||settings.getRecommendedNumReducers(length), |source|source.reducers);
        if sort && reducers > 1 && input.as_ref().is_some_and(|input| !input.isBam()) {
            return Err(Failure(
                69,
                "Range partitioning requires a local BAM input.".into(),
            ));
        }
        let split = bamPartitionSplitSize(args)?;
        let (limit, count) = ReadsSparkSource::bamPartitionLayout(
            length, split, args.get("use-nio") == Some("true"),
        );
        let partitioned = settings.useBamPartitions && input.as_ref().is_some_and(|i| i.isBam());
        if !partitioned && prepared.is_none() && length > limit && !matches!(&source, Input::LazyPartitions(_) | Input::Repartitioned(..)) {
            return Err(Failure(
                69,
                "Local Spark read output requires one input partition.".into(),
            ));
        }
        let format = if args.get("sharded-output") == Some("true") {
            ReadsWriteFormat::SHARDED
        } else {
            ReadsWriteFormat::SINGLE
        };
        let sam = format == ReadsWriteFormat::SINGLE && destination.isSam();
        let source=match source {
            Input::CustomPartitions(sample,records)=>{sample()?;Input::LazyPartitions(records)},
            source=>source,
        };
        // With one reducer the transformed RDD is evaluated by the write
        // stage itself. With range sampling evaluation precedes staging.
        let automaticIndexes = matches!(&source, Input::LazyPartitions(_));
        let duringWrite = automaticIndexes || sort
            && reducers == 1
            && matches!(&source,Input::Original(ctx) if ctx.reads.as_ref().is_some_and(|reads| reads.transform.is_some()));
        let prepare = || -> HtsResult<_> {
            Ok(match source {
                Input::CustomPartitions(..)=>unreachable!("custom sampling was evaluated"),
                Input::LazyPartitions(materialize) => {
                    let (records, sizes) = materialize()?;
                    if sizes.is_empty() || sizes.iter().sum::<usize>() != records.len() {
                        return Err(Failure(3, "Invalid local Spark partition size.".into()));
                    }
                    Partitions {
                        physical: None,
                        input: None,
                        sizes: sizes.into_iter(),
                        sorted: records.into_iter(),
                    }
                }
                Input::Repartitioned(records, sizes) | Input::Prepared(records, sizes) => Partitions {
                    physical: None,
                    input: None,
                    sizes: sizes.into_iter(),
                    sorted: records.into_iter(),
                },
                Input::Original(ctx) => {
                    let multiple = partitioned && count > 1;
                    let index = if multiple || sort && reducers > 1 {
                        inputPath.map(|p| suffix(p, ".sbi")).filter(|p| p.is_file())
                    } else {
                        None
                    };
                    Self::records(
                        ctx,
                        &header,
                        sort,
                        reducers,
                        index.is_some(),
                        settings.precedingRdds,
                        multiple.then_some(BamPartitions { split: limit, count, length, index }),
                    )?
                }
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
            return crate::gkl_bgzf::with_spark_compression(
                settings.useJdkDeflater,
                || Self::writeSharded(permissions, reads, header, path),
            );
        }
        let parts = if let Some(custom) = args.get("output-shard-tmp-dir") {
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
        let bai = !sam
            && (automaticIndexes || args.get("create-output-bam-index") != Some("false"))
            && header.getSortOrder() == SortOrder::coordinate;
        let sbi = !sam && (automaticIndexes || args.get("create-output-bam-splitting-index") != Some("false"));
        let result = if sam {
            Self::writeSam(permissions, reads, header, &part)
        } else {
            crate::gkl_bgzf::with_spark_compression(settings.useJdkDeflater, || {
                Self::writeBam(permissions, reads, header, &part, bai, sbi, settings.granularity)
            })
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

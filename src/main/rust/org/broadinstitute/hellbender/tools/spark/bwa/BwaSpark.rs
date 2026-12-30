//! GATK 4.7.0.0 BwaSpark, local partition of reads with default filters.
#![allow(non_snake_case)]
use crate::{
    bwa_argument_collection::BwaArgumentCollection, bwa_spark_engine::BwaSparkEngine,
    failure::HtsResult,
};
use ruhtsjdk::htsjdk::samtools::{GroupOrder, SAMFileHeader, SAMRecord, SortOrder};

#[derive(Default)]
pub struct BwaSpark {
    pub bwaArgs: BwaArgumentCollection,
}
impl BwaSpark {
    pub fn requiresReference(&self) -> bool {
        true
    }
    pub fn requiresReads(&self) -> bool {
        true
    }
    pub fn getDefaultReadFilters(&self) -> impl Fn(&SAMRecord) -> bool {
        |record| !record.isSecondaryOrSupplementary() && record.getReadLength() > 0
    }
    /// The caller resolves the image, preserves input partition boundaries
    /// and passes the resulting records to the Spark sink in order.
    pub fn runTool(
        &self,
        bwaEngine: &BwaSparkEngine,
        reads: &[SAMRecord],
    ) -> HtsResult<Vec<SAMRecord>> {
        let filter = self.getDefaultReadFilters();
        if self.bwaArgs.singleEndAlignment {
            bwaEngine.alignUnpaired(reads.iter().filter(|read| filter(read)))
        } else {
            let mut out = bwaEngine.alignPaired(reads)?;
            out.retain(filter);
            Ok(out)
        }
    }
}

use crate::{
    bwa_mem_index_cache::BwaMemIndex,
    failure::Failure,
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    read_walker_native::{self, library, read_filter::ReadFilter},
    reads_spark_sink::{self, ReadsSparkSink},
    reads_spark_source::ReadsSparkSource,
    spark_command_line_program::SparkCommandLineProgram,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{process::ExitCode, sync::Arc};

#[path = "SamTextPartitions.rs"]
mod sam_text_partitions;
#[path = "../transforms/markduplicates/MarkDuplicatesSparkCramPartitions.rs"]
mod cram_partitions;

/// Local BAM/SAM/CRAM executor. The resolver must supply an
/// already trusted BWA image. This layer never opens a caller-supplied
/// binary image as a native index or invokes Spark workers.
pub fn run_local(
    argv: &[String],
    resolve: impl FnOnce(&str) -> Result<Arc<BwaMemIndex>, Failure>,
) -> ExitCode {
    report(instanceMain::<BwaSpark>(argv, resolve))
}

pub(crate) fn run_os<T: LocalAlignmentJob>(args: &[std::ffi::OsString]) -> ExitCode {
    let run = || -> HtsResult<()> {
        let argv = args.iter()
            .map(|arg| arg.to_str().map(str::to_owned).ok_or("Invalid UTF-8 argument"))
            .collect::<Result<Vec<_>, _>>()?;
        instanceMain::<T>(&argv, |image| BwaMemIndex::openPinnedImage(image).map(Arc::new))
    };
    report(run())
}

pub(crate) trait LocalAlignmentJob: Sized {
    const TOOL: &'static str;
    const EXTRA_ARGS: &'static [Spec<'static>] = &[];
    const ALWAYS_PAIRED: bool = false;
    const DEFAULT_FILTERS: &'static [&'static str];
    const SORT_TO_HEADER: bool = false;
    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self>;
    fn runTool(
        &mut self,
        _args: &ParsedArguments<'_>,
        _header: &SAMFileHeader,
        _records: &mut [SAMRecord],
        _partitions: &[usize],
    ) -> HtsResult<()> {
        Ok(())
    }
}

impl LocalAlignmentJob for BwaSpark {
    const TOOL: &'static str = "BwaSpark";
    const DEFAULT_FILTERS: &'static [&'static str] =
        &["PrimaryLineReadFilter", "SeqIsStoredReadFilter"];
    fn new(_: &ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self::default())
    }
}

pub(crate) fn instanceMain<T: LocalAlignmentJob>(
    argv: &[String],
    resolve: impl FnOnce(&str) -> HtsResult<Arc<BwaMemIndex>>,
) -> HtsResult<()> {
    use BwaArgumentCollection as A;
    let mut specs = Vec::from(reads_spark_sink::ARGUMENTS);
    specs.extend([
        Spec::new(
            A::SINGLE_END_ALIGNMENT_FULL_NAME,
            A::SINGLE_END_ALIGNMENT_SHORT_NAME,
            true,
            false,
        ),
        Spec::new(
            A::BWA_MEM_INDEX_IMAGE_FULL_NAME,
            A::BWA_MEM_INDEX_IMAGE_SHORT_NAME,
            false,
            false,
        ),
        Spec::new(
            crate::spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME,
            "",
            false,
            false,
        ),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        #[cfg(feature = "htsjdk-libdeflate")]
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("bam-partition-size", "", false, false),
        Spec::new("use-nio", "", true, false),
    ]);
    for mut spec in read_walker_native::ARGS.iter().copied() {
        match spec.name {
            "reference" | "output" => spec.required = true,
            "disable-bam-index-caching"
            | "add-output-sam-program-record"
            | "add-output-vcf-command-line"
            | "disable-sequence-dictionary-validation" => continue,
            _ => {}
        }
        specs.push(spec);
    }
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    specs.extend_from_slice(T::EXTRA_ARGS);
    let parser = CommandLineArgumentParser::new(&specs);
    let args = parser
        .parseArguments(argv)
        .map_err(|e| Failure(1, e.message))?;
    crate::command_line_program_native::checkTempDir(args.get("tmp-dir"))?;
    let bwaArgs = A {
        indexImageFile: args
            .get(A::BWA_MEM_INDEX_IMAGE_FULL_NAME)
            .map(str::to_owned),
        singleEndAlignment: !T::ALWAYS_PAIRED && args.get(A::SINGLE_END_ALIGNMENT_FULL_NAME) == Some("true"),
    };
    let mut job = T::new(&args)?;
    let program = SparkCommandLineProgram::new(T::TOOL, &args);
    program.doWorkWithProperties(&args, reads_spark_sink::takeUMask, |context, mask| {
        let settings = reads_spark_sink::validateOutput(&args, mask)?;
        let reference = args.get("reference").ok_or("Missing reference")?;
        let spec = HtsPath::new(reference).map_err(user)?;
        let (referencePath, dict) = GATKSparkTool::initializeReference(&spec)?;
        if args.values("input").len() > 1 {
            return Err(user(
                "Sorry, we only support a single reads input for for this spark tool.",
            ));
        }
        let input = args.get("input").ok_or("Missing reads")?;
        let path = HtsPath::new(input).map_err(user)?;
        let sam = path.isSam();
        let cram = path.isCram();
        let split = bamPartitionSplitSize(&args)?;
        // GATKSparkTool's Disq traversal discovers default BAI/CRAI files;
        // it does not forward the explicit read-index argument.
        let mut source = ReadsSparkSource::withIndex(
            input, &args, Some(referencePath), context.workers, split, None,
        )?;
        let length = path.toPath().map_err(user)?.metadata().map_err(user)?.len();
        let (limit, parts) = ReadsSparkSource::bamPartitionLayout(
            length,
            split,
            // Disq's SAM source always uses Hadoop TextInputFormat.
            !sam && args.get("use-nio") == Some("true"),
        );
        if !path.isBam() && !sam && !cram {
            return Err(Failure(69, "Local BWA alignment requires BAM, SAM or CRAM input.".into()));
        }
        let mut sbi = path.toPath().map_err(user)?.as_os_str().to_owned();
        sbi.push(".sbi");
        let hasSbi = path.isBam() && std::path::Path::new(&sbi).is_file();
        if path.isBam() && parts > 1 {
            source.includeFileSource()?;
        }
        let mut indexed = if hasSbi && parts > 1 {
            Some(crate::reads_spark_source::IndexedBamSplits::open(
                std::path::Path::new(&sbi), length, limit, parts,
            )?)
        } else {
            None
        };
        let sort = T::SORT_TO_HEADER || args.get("sharded-output") == Some("true");
        let reducers = settings.getRecommendedNumReducers(length);
        // BwaSpark selects NoValidationCollection because unaligned
        // inputs need not have a matching sequence dictionary.
        let (intervals, mut unmapped) = GATKSparkTool::initializeIntervals(&args, Some(&dict))?;
        if !sam && intervals.is_some() && !source.hasIndex() {
            let uri = path.getURI().replacen("file:///", "file:/", 1);
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {uri}")));
        }
        let unplacedPartition = if cram && unmapped {
            cram_unplaced_partition(&path, referencePath, &args, limit, parts)?
        } else { None };
        if cram && unmapped && unplacedPartition.is_none() {
            // Disq does not run queryUnmapped when the converted CRAI has
            // no last mapped linear bin, even for an all-unmapped file.
            unmapped = false;
        }
        let header = BwaSparkEngine::prepareHeader(source.sharedHeader(), Some(&dict))?;
        let mut filters = read_walker_native::sam::spark_filters(
            &args,
            T::DEFAULT_FILTERS,
        )?;
        let output = args.get("output").ok_or("Missing output")?;
        // A queryname shuffle for duplicate marking forces Spark to
        // evaluate the preceding alignment stage before output staging.
        let shuffle = T::ALWAYS_PAIRED && header.getSortOrder() != SortOrder::queryname
            && header.getGroupOrder() != GroupOrder::query;
        // RangePartitioner samples the keys of the pair RDD. Relative to
        // ReadsSparkSink, alignment adds a mapPartitions and duplicate
        // marking adds its own shuffle stages before the output sort.
        // Relative to unindexed BAM, Disq allocates one fewer RDD for
        // CRAM/indexed BAM and two fewer for SAM, for both header loading
        // and the read traversal. Preserve the sampling seed for shards.
        let keyRdd = 15 - 2 * u32::from(hasSbi || cram) - 4 * u32::from(sam)
            + 4 * u32::from(source.readNameGrouped) + 1
            + 13 * u32::from(T::ALWAYS_PAIRED);
        let compute = || -> HtsResult<(Vec<SAMRecord>, Vec<usize>)> {
            // Spark opens the worker index when this partition is evaluated.
            // Errors must leave the same staging directory as the Spark writer.
            let index = resolve(&bwaArgs.imageForReference(reference))?;
            let engine = BwaSparkEngine::fromBroadcast(index, header.clone(), context.workers);
            let mut grouped = source.fixPartitionsIfQueryGrouped();
            let sourceHeader = source.sharedHeader();
            let mut before = if bwaArgs.singleEndAlignment {
                std::mem::take(&mut filters)
            } else {
                Vec::new()
            };
            let mut prefilter = ReadFilter::fromList(&mut before, sourceHeader.getSequenceDictionary())?;
            let mut postfilter = ReadFilter::fromList(&mut filters, header.getSequenceDictionary())?;
            let mut input = Vec::new();
            let mut records = Vec::new();
            let mut sizes = Vec::new();
            // A BWA batch has its own insert-size distribution. Never join
            // physically adjacent batches, even for a single output reducer.
            let mut align = |batch: &mut Vec<SAMRecord>| -> HtsResult<()> {
                let start = records.len();
                if bwaArgs.singleEndAlignment {
                    records.extend(engine.alignUnpaired(&*batch)?);
                } else {
                    for record in engine.alignPaired(&*batch)? {
                        if postfilter.test(&record)? {
                            records.push(record);
                        }
                    }
                }
                sizes.push(records.len() - start);
                batch.clear();
                Ok(())
            };
            let mut current = 0;
            let mut accept = |read: SAMRecord, mut id: usize| -> HtsResult<()> {
                // Spark shifts each split's leading query-name group to
                // its predecessor before running any read filters.
                if let Some(groups) = grouped.as_mut() {
                    id = groups.putReadsWithTheSameNameInTheSamePartition(id, read.getReadName());
                }
                if id < current {
                    return Err(Failure(69, "Non-monotonic BWA input split order.".into()));
                }
                while current < id {
                    align(&mut input)?;
                    current += 1;
                }
                if !bwaArgs.singleEndAlignment || prefilter.test(&read)? {
                    input.push(read);
                }
                Ok(())
            };
            if sam {
                use ruhtsjdk::htsjdk::samtools::{SAMLineParser, ValidationStringency};
                use std::{fs::File, io::BufReader};
                let parser = SAMLineParser::withStringency(
                    source.sharedHeader(),
                    ValidationStringency::valueOf(args.get("read-validation-stringency").unwrap_or("SILENT"))
                        .map_err(user)?,
                );
                let file = File::open(path.toPath().map_err(user)?).map_err(user)?;
                let mut lines = sam_text_partitions::SamTextPartitions::new(BufReader::new(file), limit, parts);
                while let Some((partition, line)) = lines.next_line().map_err(user)? {
                    // This is Disq's SAM source filter, not a second SAM parser.
                    if line.starts_with('@') {
                        continue;
                    }
                    let read = parser.parseLine(&line).map_err(|error| {
                        Failure(3, format!("{}: {error}", error.className()))
                    })?;
                    if read_overlaps_traversal(&read, intervals.as_deref(), unmapped)? {
                        accept(read, partition)?;
                    }
                }
            } else if cram && parts > 1 {
                let mut containers = cram_partitions::CramRecordPartitions::open(
                    path.toPath().map_err(user)?, limit, parts,
                )?;
                let mut batches: Vec<Vec<SAMRecord>> = (0..parts).map(|_| Vec::new()).collect();
                // A CRAM record has no BAM virtual offset. Pair the decoded
                // stream with each container's record count, preserving
                // physical batches before query-group transfer and filters.
                source.forEachOwnedRead(Vec::new(), None, false, |read| {
                    let partition = containers.next_partition()?;
                    if read_overlaps_traversal(&read, intervals.as_deref(), unmapped)? {
                        // Disq appends queryUnmapped to the partition holding
                        // the last linear-bin pointer, not the physical offset
                        // of each unplaced record. Buffer before batch alignment
                        // because that pointer may precede later mapped reads.
                        let partition = if read.getReadUnmappedFlag() && read.getAlignmentStart() == 0 {
                            unplacedPartition.unwrap_or(partition)
                        } else { partition };
                        batches[partition].push(read);
                    }
                    Ok(())
                })?;
                containers.finish()?;
                for (partition, batch) in batches.into_iter().enumerate() {
                    for read in batch { accept(read, partition)?; }
                }
            } else {
                source.forEachOwnedRead(Vec::new(), intervals.as_deref(), unmapped, |read| {
                    let id = match indexed.as_mut() {
                        Some(index) => index.partition(&read)?,
                        None => ReadsSparkSource::bamPartitionIndex(&read, limit, parts)?,
                    };
                    accept(read, id)
                })?;
            }
            drop(accept);
            while current < parts {
                align(&mut input)?;
                current += 1;
            }
            drop(input);
            job.runTool(&args, &header, &mut records, &sizes)?;
            if sort {
                sizes = ReadsSparkSink::sortPartitionedReads(
                    &mut records, &sizes, &header, reducers, keyRdd,
                )?;
            }
            Ok((records, sizes))
        };
        if shuffle || (sort && reducers > 1) {
            let reads = compute()?;
            ReadsSparkSink::writeLazyPartitions(&args, header.clone(), settings, output, || Ok(reads))
        } else {
            ReadsSparkSink::writeLazyPartitions(&args, header.clone(), settings, output, compute)
        }
    })
}

fn cram_unplaced_partition(
    path: &HtsPath,
    reference: &std::path::Path,
    args: &ParsedArguments,
    split: u64,
    count: usize,
) -> HtsResult<Option<usize>> {
    use ruhtsjdk::htsjdk::samtools::SamReader;
    let mut reader = read_walker_native::open_bound_reader(
        path, None, Some(reference),
        args.get("read-validation-stringency").unwrap_or("SILENT"), true,
    )?;
    let offset = reader.indexing().getIndex().map_err(user)?
        .getStartOfLastLinearBin().map_err(user)?;
    reader.close().map_err(user)?;
    Ok((offset >= 0).then(|| (((offset as u64 >> 16) / split) as usize).min(count - 1)))
}

/// Disq filters parsed records before moving leading query-name groups across
/// physical partition boundaries. CRAM still requires a CRAI for intervals.
fn read_overlaps_traversal(
    read: &SAMRecord,
    intervals: Option<&[crate::simple_interval::SimpleInterval]>,
    unmapped: bool,
) -> HtsResult<bool> {
    let Some(intervals) = intervals else { return Ok(true); };
    if unmapped && read.getReadUnmappedFlag() && read.getAlignmentStart() == 0 {
        return Ok(true);
    }
    let Some(contig) = read.getContig() else { return Ok(false); };
    let end = read.getAlignmentEnd().map_err(|error| Failure(3, error.to_string()))?;
    Ok(intervals.iter().any(|interval| {
        interval.getContig() == contig
            && read.getAlignmentStart() <= interval.getEnd()
            && end >= interval.getStart()
    }))
}

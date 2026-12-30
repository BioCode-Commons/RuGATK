//! GATKSparkTool's ordered union for MarkDuplicatesSpark's multiple inputs.
use super::*;
use crate::{
    gatk_tool_native::sequences,
    read_walker_native::{self, read_filter::ReadFilter},
    sequence_dictionary_utils::validateDictionaries,
    spark_context_factory::LocalSparkContext,
};
use ruhtsjdk::htsjdk::samtools::{SamFileHeaderMerger, SAMLineParser, ValidationStringency};
use std::{collections::HashMap, fs::File, io::BufReader};

#[path = "MarkDuplicatesSparkCramPartitions.rs"]
mod cram_partitions;

struct Input {
    path: HtsPath,
    source: ReadsSparkSource,
    length: u64,
    split: u64,
    count: usize,
    sbi: std::path::PathBuf,
    has_sbi: bool,
    header_rdds: u32,
}

pub(crate) fn run(
    context: &LocalSparkContext,
    args: &ParsedArguments,
    settings: WriteArguments,
    options: Options,
) -> HtsResult<()> {
    let mut filters = read_walker_native::sam::spark_filters(args, getDefaultReadFilters())?;
    let reference_path = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
    let (reference, reference_dictionary) = match reference_path.as_ref() {
        Some(spec) => {
            let (path, dictionary) = GATKSparkTool::initializeReference(spec)?;
            (Some(path), Some(dictionary))
        }
        None => (None, None),
    };
    let split_size = bamPartitionSplitSize(args)?;
    let nio = args.get("use-nio") == Some("true");
    let mut inputs: Vec<Input> = Vec::new();
    let mut positions = HashMap::new();
    let mut header_rdds = 0u32;
    // GATKSparkTool reads each operand's header, then retains unique GATKPath
    // entries in insertion order. Repeating an input must not duplicate reads.
    for raw in args.values("input") {
        let path = HtsPath::new(raw).map_err(user)?;
        let source = ReadsSparkSource::withIndex(raw, args, reference, context.workers, split_size, None)?;
        let local = path.toPath().map_err(user)?;
        let length = local.metadata().map_err(user)?.len();
        let (split, count) = ReadsSparkSource::bamPartitionLayout(length, split_size, nio && !path.isSam());
        let mut sbi = local.as_os_str().to_owned();
        sbi.push(".sbi");
        let sbi = std::path::PathBuf::from(sbi);
        let has_sbi = path.isBam() && sbi.is_file();
        // Disq builds lazy read RDDs even for getHeader(): SAM=3, BAM=5
        // (4 with SBI), CRAM=4. Adapter map/filter add two when traversed.
        let rdds = if path.isSam() { 3 } else if path.isBam() && !has_sbi { 5 } else { 4 };
        header_rdds += rdds;
        let key = path.getURI().to_owned();
        let input = Input { path, source, length, split, count, sbi, has_sbi, header_rdds: rdds };
        if let Some(&position) = positions.get(&key) {
            inputs[position] = input;
        } else {
            positions.insert(key, inputs.len());
            inputs.push(input);
        }
    }
    let headers = inputs.iter().map(|input| {
        input.source.getInputHeader()?.tryClone().map(Arc::new).map_err(user)
    }).collect::<HtsResult<Vec<_>>>()?;
    let sort_order = if headers.len() > 1 { SortOrder::unsorted } else { headers[0].getSortOrder() };
    let merger = SamFileHeaderMerger::new(sort_order, headers, true).map_err(user)?;
    let mut header = merger.getMergedHeader().tryClone().map_err(user)?;
    let treat_unsorted = args.get("treat-unsorted-as-querygroup-ordered") == Some("true");
    let allow_sort = args.get("allow-multiple-sort-orders-in-input") == Some("true");
    if args.values("input").len() > 1 && !allow_sort {
        for input in &inputs {
            let original = input.source.getInputHeader()?;
            if !treatAsReadGroupOrdered(original, treat_unsorted) {
                return Err(user(format!("Multiple inputs to MarkDuplicatesSpark detected. MarkDuplicatesSpark requires all inputs to be queryname sorted or querygroup-sorted for multi-input processing but input {} was sorted in {} order", input.path.getRawInputString(), original.toString())));
            }
        }
        header.setGroupOrder(GroupOrder::query);
    } else if args.values("input").len() == 1 && treat_unsorted
        && matches!(header.getSortOrder(), SortOrder::unknown | SortOrder::unsorted)
    {
        header.setGroupOrder(GroupOrder::query);
    }
    let dictionary = header.getSequenceDictionary();
    let (intervals, unmapped) = GATKSparkTool::initializeIntervals(args, reference_dictionary.as_ref().or(Some(dictionary)))?;
    if let Some(reference_dictionary) = reference_dictionary.as_ref() {
        if args.get("disable-sequence-dictionary-validation") != Some("true") {
            validateDictionaries("reference", &sequences(reference_dictionary)?, "reads", &sequences(dictionary)?, inputs.iter().any(|input| input.source.isCram))?;
        }
    }
    let reducers = settings.getRecommendedNumReducers(inputs.iter().map(|input| input.length).sum());
    let merged = Arc::new(header.tryClone().map_err(user)?);
    let mut filter = ReadFilter::fromList(&mut filters, dictionary)?;
    let mut reads = Vec::new();
    let mut sizes = Vec::new();
    let mut next_rdd = header_rdds + inputs.len().saturating_sub(1) as u32 + 1; // ordered unions and final read filter
    for input in inputs {
        let Input { path, mut source, length, split, count, sbi, has_sbi, header_rdds } = input;
        let sam = path.isSam();
        if intervals.is_some() && !sam && !source.hasIndex() {
            let uri = path.getURI().replacen("file:///", "file:/", 1);
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {uri}")));
        }
        next_rdd += header_rdds + 2;
        let mut grouped = source.fixPartitionsIfQueryGrouped();
        if grouped.is_some() { next_rdd += 4; }
        if count > 1 && path.isBam() { source.includeFileSource()?; }
        let mut indexed = if count > 1 && has_sbi {
            Some(IndexedBamSplits::open(&sbi, length, split, count)?)
        } else { None };
        let mut input_sizes = vec![0usize; count];
        let mut previous = 0;
        let mut accept = |mut read: SAMRecord, mut partition: usize| -> HtsResult<()> {
            // Apply each file's boundary transfer before the global read filter.
            // Do not join the final group of one file with the first of another.
            if let Some(grouped) = grouped.as_mut() {
                partition = grouped.putReadsWithTheSameNameInTheSamePartition(partition, read.getReadName());
            }
            if partition < previous { return Err(Failure(69, "Non-monotonic alignment split order.".into())); }
            previous = partition;
            // Spark adapters are headerless and use the merged dictionary by
            // sequence name. It does not rewrite RG/PG tags on header collision.
            read.setHeaderStrict(merged.clone()).map_err(user)?;
            if filter.test(&read)? {
                input_sizes[partition] += 1;
                reads.push(read);
            }
            Ok(())
        };
        if sam {
            let parser = SAMLineParser::withStringency(source.sharedHeader(), ValidationStringency::valueOf(args.get("read-validation-stringency").unwrap_or("SILENT")).map_err(user)?);
            let file = File::open(path.toPath().map_err(user)?).map_err(user)?;
            let mut lines = super::sam_text_partitions::SamTextPartitions::new(BufReader::new(file), split, count);
            while let Some((partition, line)) = lines.next_line().map_err(user)? {
                if line.starts_with('@') { continue; }
                let read = parser.parseLine(&line).map_err(|error| Failure(3, format!("{}: {error}", error.className())))?;
                if sam_overlaps(&read, intervals.as_deref(), unmapped)? { accept(read, partition)?; }
            }
        } else if path.isCram() && count > 1 {
            let mut containers = cram_partitions::CramRecordPartitions::open(path.toPath().map_err(user)?, split, count)?;
            // CRAM records do not expose a BAM virtual offset. Traverse the
            // decoded stream once and pair its record counts with container
            // headers, applying intervals before the query-name transfer.
            // The standard index requirement above still applies to -L.
            source.forEachOwnedRead(Vec::new(), None, false, |read| {
                let partition = containers.next_partition()?;
                if sam_overlaps(&read, intervals.as_deref(), unmapped)? {
                    accept(read, partition)?;
                }
                Ok(())
            })?;
            containers.finish()?;
        } else {
            source.forEachOwnedRead(Vec::new(), intervals.as_deref(), unmapped, |read| {
                let partition = match indexed.as_mut() {
                    Some(indexed) => indexed.partition(&read)?,
                    None => ReadsSparkSource::bamPartitionIndex(&read, split, count)?,
                };
                accept(read, partition)
            })?;
        }
        drop(accept);
        sizes.extend(input_sizes);
    }
    drop(filter);
    let sort_names = !treatAsReadGroupOrdered(&header, false);
    // The existing finishing step counts the four query-boundary RDDs in
    // its grouped-input base. These were already allocated for each file.
    let first_rdd = next_rdd + 1 - if sort_names { 0 } else { 4 };
    finish(reads, sizes, header, args, settings, options, reducers, first_rdd, sort_names, true)
}

fn sam_overlaps(read: &SAMRecord, intervals: Option<&[crate::simple_interval::SimpleInterval]>, unmapped: bool) -> HtsResult<bool> {
    let Some(intervals) = intervals else { return Ok(true); };
    if unmapped && read.getReadUnmappedFlag() && read.getAlignmentStart() == 0 { return Ok(true); }
    let Some(contig) = read.getContig() else { return Ok(false); };
    let end = read.getAlignmentEnd().map_err(user)?;
    Ok(intervals.iter().any(|interval| interval.getContig() == contig && read.getAlignmentStart() <= interval.getEnd() && end >= interval.getStart()))
}

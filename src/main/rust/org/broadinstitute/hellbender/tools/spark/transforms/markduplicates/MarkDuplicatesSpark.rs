//! Local MarkDuplicatesSpark with RuPicard optical duplicate detection.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    headerless_sam_record_coordinate_comparator::HeaderlessSAMRecordCoordinateComparator,
    mark_duplicates_spark_arguments::{
        DuplicateTaggingPolicy, MarkDuplicatesSparkArgumentCollection,
    },
    mark_duplicates_spark_utils::{readHasMappedMate, transformToDuplicateNames},
    optical_duplicates_arguments,
    read_query_name_comparator::ReadQueryNameComparator,
    read_walker_native::mapped,
    reads_spark_sink::{ReadsSparkSink, WriteArguments},
    reads_spark_source::{IndexedBamSplits, ReadsSparkSource},
    revert_sam_spark::putReadsWithTheSameNameInTheSamePartition,
    spark_utils::sortUsingPartitionedElementsAsKeys,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{GroupOrder, SAMFileHeader, SAMRecord, SAMTagValue, SortOrder},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_core::picard::sam::markduplicates::util::optical_duplicate_finder::OpticalDuplicateFinder;
use std::sync::Arc;

pub(crate) const ARGUMENTS: [Spec<'static>; 3] = [
    Spec::new("metrics-file", "M", false, false),
    Spec::new("allow-multiple-sort-orders-in-input", "", true, false),
    Spec::new("treat-unsorted-as-querygroup-ordered", "", true, false),
];
pub(crate) const NO_OPTICAL_MARKER: i32 = -1;
pub(crate) const OPTICAL_DUPLICATE_MARKER: i32 = -2;

pub(crate) fn getDefaultReadFilters() -> &'static [&'static str] {
    &["AllowAllReadsReadFilter"]
}

pub(crate) struct Options {
    finder: OpticalDuplicateFinder,
    md: MarkDuplicatesSparkArgumentCollection,
}
fn treatAsReadGroupOrdered(header: &SAMFileHeader, unsorted: bool) -> bool {
    header.getSortOrder() == SortOrder::queryname
        || header.getGroupOrder() == GroupOrder::query
        || unsorted
            && matches!(
                header.getSortOrder(),
                SortOrder::unknown | SortOrder::unsorted
            )
}

pub(crate) fn customCommandLineValidation(args: &ParsedArguments) -> HtsResult<Options> {
    let md = MarkDuplicatesSparkArgumentCollection::parse(args, true)?;
    let finder = optical_duplicates_arguments::finder(args)?;
    if args.values("input").len() > 1 {
        if args.get("allow-multiple-sort-orders-in-input") != Some("true") {
            for path in args.values("input") {
                let reader = ReadsSparkSource::new(path, args, None, 1, 0)?;
                let header = reader.getInputHeader()?;
                if !treatAsReadGroupOrdered(
                    header,
                    args.get("treat-unsorted-as-querygroup-ordered") == Some("true"),
                ) {
                    return Err(user(format!("Multiple inputs to MarkDuplicatesSpark detected. MarkDuplicatesSpark requires all inputs to be queryname sorted or querygroup-sorted for multi-input processing but input {path} was sorted in {} order",header.toString())));
                }
            }
        }
        return Err(Failure(
            69,
            "Local duplicate marking requires a single input file.".into(),
        ));
    }
    Ok(Options { finder, md })
}

impl Options {
    pub(crate) fn forAlignment(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        // The pipeline exposes the marking arguments but no finder overrides.
        Ok(Self {
            finder: optical_duplicates_arguments::finder(args)?,
            md: MarkDuplicatesSparkArgumentCollection::parse(args, false)?,
        })
    }
}

pub(crate) fn mark(
    reads: &mut [SAMRecord],
    partitions: &[usize],
    header: &SAMFileHeader,
    options: &mut Options,
    command: &ParsedArguments,
) -> HtsResult<()> {
    let mut metrics = std::collections::HashMap::new();
    let args = &options.md;
    let markOptical = args.taggingPolicy != DuplicateTaggingPolicy::DontTag;
    let winners = transformToDuplicateNames(
        header,
        args,
        &mut options.finder,
        reads,
        partitions,
        markOptical,
    )?;
    let markUnmappedMates = !args.dontMarkUnmappedMates;
    let mut remaining = reads;
    for (mut names, &size) in winners.into_iter().zip(partitions) {
        let (chunk, rest) = remaining.split_at_mut(size);
        remaining = rest;
        for read in chunk {
            let mut optical = 0;
            read.setDuplicateReadFlag(false);
            read.setAttribute("DT", None).map_err(user)?;
            let name = read.getReadName().ok_or("Missing read name")?;
            match names.get_mut(name) {
                Some(v) if *v == OPTICAL_DUPLICATE_MARKER => {
                    read.setDuplicateReadFlag(true);
                    read.setAttribute("DT", SAMTagValue::String("SQ".into()))
                        .map_err(user)?;
                }
                Some(count) => {
                    if markUnmappedMates || mapped(read) {
                        optical = (*count).max(0);
                        *count = NO_OPTICAL_MARKER;
                    }
                }
                None => {
                    if mapped(read) || (readHasMappedMate(read) && markUnmappedMates) {
                        read.setDuplicateReadFlag(true);
                        if args.taggingPolicy == DuplicateTaggingPolicy::All {
                            read.setAttribute("DT", SAMTagValue::String("LB".into()))
                                .map_err(user)?;
                        }
                    }
                }
            }
            if command.has("metrics-file") {
                crate::mark_duplicates_spark_utils::generateMetrics(
                    header,
                    read,
                    optical,
                    &mut metrics,
                )?;
            }
        }
    }
    if let Some(path) = command.get("metrics-file") {
        use rupicard_core::picard::sam::util::read_name_parser::ReadNameParser;
        let fields = [
            ("output", None),
            ("metrics-file", None),
            ("allow-multiple-sort-orders-in-input", Some("false")),
            ("treat-unsorted-as-querygroup-ordered", Some("false")),
            ("duplicate-scoring-strategy", Some("SUM_OF_BASE_QUALITIES")),
            ("do-not-mark-unmapped-mates", Some("false")),
            ("duplicate-tagging-policy", Some("DontTag")),
            ("remove-all-duplicates", Some("false")),
            ("remove-sequencing-duplicates", Some("false")),
            ("flow-quality-sum-strategy", Some("false")),
            ("single-end-reads-end-position-significant", Some("false")),
            ("flow-end-pos-uncertainty", Some("0")),
            ("single-end-reads-clipping-is-end", Some("false")),
            ("flow-skip-start-homopolymers", Some("0")),
            ("flow-q-is-known-end", Some("false")),
            ("flowbased", Some("false")),
            (
                "read-name-regex",
                Some(ReadNameParser::DEFAULT_READ_NAME_REGEX),
            ),
            ("optical-duplicate-pixel-distance", Some("100")),
        ];
        let headers = crate::metrics_collector_spark_tool::getDefaultHeaders(
            "MarkDuplicatesSpark",
            command,
            &fields,
        )?;
        crate::mark_duplicates_spark_utils::saveMetricsRDD(header, metrics, headers, path)?;
    }
    Ok(())
}

pub(crate) fn runTool(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    settings: WriteArguments,
    mut options: Options,
) -> HtsResult<()> {
    let mut source = ctx.reads.ok_or("Missing reads")?;
    let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
    if ctx.intervals.is_some() && !source.hasIndex() {
        let path = input.getURI().replacen("file:///", "file:/", 1);
        return Err(Failure(3,format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {path}")));
    }
    let path = input.toPath().map_err(user)?;
    let length = path.metadata().map_err(user)?.len();
    let reducers = settings.getRecommendedNumReducers(length);
    let (split, count) = ReadsSparkSource::bamPartitionLayout(
        length, bamPartitionSplitSize(args)?, args.get("use-nio") == Some("true"),
    );
    if (reducers > 1 || count > 1) && !input.isBam() {
        return Err(Failure(
            69,
            "Range partitioning requires a local BAM input.".into(),
        ));
    }
    let mut index = path.as_os_str().to_owned();
    index.push(".sbi");
    let index = std::path::Path::new(&index);
    let hasSbi = (reducers > 1 || count > 1) && index.is_file();
    // Spark samples each input partition independently, including empty
    // splits. Only multi-split BAMs need the per-record virtual offsets.
    if count > 1 {
        source.includeFileSource()?;
    }
    let mut indexed = if count > 1 && hasSbi {
        Some(IndexedBamSplits::open(index, length, split, count)?)
    } else {
        None
    };
    let mut header = source.getHeader().tryClone().map_err(user)?;
    let treatUnsorted = args.get("treat-unsorted-as-querygroup-ordered") == Some("true");
    if treatUnsorted
        && matches!(
            header.getSortOrder(),
            SortOrder::unknown | SortOrder::unsorted
        )
    {
        header.setGroupOrder(GroupOrder::query);
    }
    let mut inputSizes = vec![0usize; count];
    let mut previous = 0;
    let mut reads = Vec::new();
    source.forEachOwnedRead(
        ctx.filters,
        ctx.intervals.as_deref(),
        ctx.unmapped,
        |read| {
            if count > 1 {
                let partition = match indexed.as_mut() {
                    Some(index) => index.partition(&read)?,
                    None => ReadsSparkSource::bamPartitionIndex(&read, split, count)?,
                };
                if partition < previous {
                    return Err(Failure(69, "Non-monotonic BAM split order.".into()));
                }
                inputSizes[partition] += 1;
                previous = partition;
            }
            reads.push(read);
            Ok(())
        },
    )?;
    // A queryname sort allocates nine RDDs including the transfer of
    // boundary groups. Already grouped reads enter after the four RDDs
    // created by ReadsSparkSource for the same boundary transfer.
    let sortNames = !treatAsReadGroupOrdered(&header, treatUnsorted);
    let firstRdd = 14 - 2 * u32::from(hasSbi);
    if count == 1 {
        inputSizes[0] = reads.len();
    }
    let sizes = if sortNames {
        sortUsingPartitionedElementsAsKeys(&mut reads, &inputSizes, reducers, firstRdd, |a, b| {
            ReadQueryNameComparator.compare(a, b).map(|i| i.cmp(&0))
        })?
    } else {
        inputSizes
    };
    let mut partitions = putReadsWithTheSameNameInTheSamePartition(&reads, sizes)?;
    if options.md.removeSequencingDuplicates
        && options.md.taggingPolicy == DuplicateTaggingPolicy::DontTag
    {
        options.md.taggingPolicy = DuplicateTaggingPolicy::OpticalOnly;
    }
    mark(&mut reads, &partitions, &header, &mut options, args)?;
    let filtering = options.md.removeAllDuplicates || options.md.removeSequencingDuplicates;
    if filtering {
        let mut sizes = partitions
            .clone()
            .into_iter()
            .enumerate()
            .flat_map(|(i, n)| std::iter::repeat_n(i, n));
        reads.retain(|read| {
            let i = sizes
                .next()
                .expect("partition size matches the sorted read count");
            let remove = if options.md.removeAllDuplicates {
                read.getDuplicateReadFlag()
            } else {
                matches!(read.getStringAttribute("DT"), Ok(Some("SQ")))
            };
            if remove {
                partitions[i] -= 1;
            }
            !remove
        });
    }
    header.setSortOrder(SortOrder::coordinate);
    let rddId = firstRdd
        + if sortNames { 23 } else { 18 }
        + u32::from(filtering)
        + 3 * u32::from(args.has("metrics-file"));
    let comparator = HeaderlessSAMRecordCoordinateComparator { header: &header };
    let sizes =
        sortUsingPartitionedElementsAsKeys(&mut reads, &partitions, reducers, rddId, |a, b| {
            Ok(comparator.compare(a, b))
        })?;
    ReadsSparkSink::writeRepartitionedReads(
        reads,
        sizes,
        args,
        Arc::new(header),
        settings,
        args.get("output").ok_or("Missing output")?,
    )
}

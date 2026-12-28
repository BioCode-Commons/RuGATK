//! Local Spark-style allelic counting over a single coordinate-sorted input.
#![allow(non_snake_case)]
use crate::{
    allelic_count_collector_native::AllelicCountCollector,
    collect_allelic_counts::{
        self, CollectAllelicCounts, DEFAULT_MINIMUM_BASE_QUALITY, MINIMUM_BASE_QUALITY_LONG_NAME,
    },
    collect_read_counts::{countOutput, resolveDefaultReadFilters, runWithReadFilters},
    copy_number_argument_validation_utils::{integer, validateOutputFiles},
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    locus_walker_native::MAX_DEPTH_PER_SAMPLE_NAME,
    locus_walker_spark::{self, LocusWalkerSpark},
    read_walker_native::{sam::ResolvedReadFilters, Predicate},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::RequiredIntervalArgumentCollection,
    sequence_dictionary_utils::validateDictionaries,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    simple_sample_metadata::SimpleSampleMetadata,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

fn distributedCount(
    metadata: &SimpleSampleLocatableMetadata,
    minimumBaseQuality: i32,
) -> CollectAllelicCounts {
    CollectAllelicCounts::new(metadata.clone(), minimumBaseQuality)
}

fn combineAllelicCountCollectors(
    a: AllelicCountCollector,
    b: AllelicCountCollector,
) -> AllelicCountCollector {
    AllelicCountCollector::combine(a, b)
}

fn run(args: &ParsedArguments) -> HtsResult<()> {
    let minimumBaseQuality = integer(
        args,
        MINIMUM_BASE_QUALITY_LONG_NAME,
        DEFAULT_MINIMUM_BASE_QUALITY,
    )?;
    if minimumBaseQuality < 0 {
        return Err(Failure(1,format!("Argument minimum-base-quality has a bad value: {minimumBaseQuality}. minimum allowed value 0")));
    }
    let depth = integer(args, MAX_DEPTH_PER_SAMPLE_NAME, 0)?;
    let readShardSize = integer(args, "read-shard-size", 10000)?;
    // GATKSparkTool accepts a long; ReadsSparkSource narrows it to an int.
    // Validate it before starting Spark, even if no shard will be emitted.
    let splitSize = crate::gatk_spark_tool::bamPartitionSplitSize(args)?;
    let resolved = resolveDefaultReadFilters(
        args, &["output", "reference", "input", "intervals"],
    )?;
    let mut filters = resolved.predicates(args)?;
    crate::command_line_program_native::checkTempDir(args.get("tmp-dir"))?;
    crate::spark_command_line_program::SparkCommandLineProgram::new("CollectAllelicCountsSpark", args)
        .doWork(args, |context| {
            let spark = LocusWalkerSpark::new(args, readShardSize, context.workers)
                .withBamPartitionSplitSize(splitSize);
            processAlignments(args, &spark, minimumBaseQuality, depth, &resolved, &mut filters)
        })
}

fn processAlignments(
    args: &ParsedArguments<'_>,
    spark: &LocusWalkerSpark,
    minimumBaseQuality: i32,
    depth: i32,
    resolved: &ResolvedReadFilters,
    filters: &mut [Predicate<'_>],
) -> HtsResult<()> {
    if args.values("input").len() != 1 {
        return Err(user(
            "Sorry, we only support a single reads input for for this spark tool.",
        ));
    }
    let raw = args.get("reference").ok_or("Missing reference")?;
    // Barclay accepts explicit null as a supplied scalar, leaving the
    // reference specifier absent. A literal path named "null" is not opened.
    let spec = (raw != "null").then(|| HtsPath::new(raw).map_err(user)).transpose()?;
    let backing = if let Some(spec) = &spec {
        let path = spec.toPath().map_err(user)?;
        if !spec.isFasta() {
            // Spark validates the reference and CRAM compatibility first.
            crate::gatk_spark_tool::GATKSparkTool::initializeReference(spec)?;
            let input = HtsPath::new(&args.values("input")[0]).map_err(user)?;
            crate::reads_spark_source::ReadsSparkSource::checkCramReference(&input, Some(path))?;
        }
        Some((path, ReferenceContext::new(path)?))
    } else {
        let input = HtsPath::new(&args.values("input")[0]).map_err(user)?;
        crate::reads_spark_source::ReadsSparkSource::checkCramReference(&input, None)?;
        None
    };
    crate::reads_spark_source::ReadsSparkSource::checkHadoopHeaderPath(&args.values("input")[0])?;
    let mut source = LocusWalkerSpark::openReads(args, backing.as_ref().map(|(path, _)| *path))?;
    let header = source.getHeader();
    let dict = header.getSequenceDictionary();
    let master = match &backing {
        Some((_, reference)) => reference.getSequenceDictionary()?,
        None => dict,
    };
    let intervals = RequiredIntervalArgumentCollection::new(args).getIntervals(args, master)?;
    if backing.is_some() && args.get("disable-sequence-dictionary-validation") != Some("true") {
        validateDictionaries(
            "reference",
            &sequences(master)?,
            "reads",
            &sequences(dict)?,
            source.has_cram,
        )?;
    }
    // Java divides each mapped interval into shards. With only unmapped
    // records requested, no division (or shard-size validation) runs.
    let emptyBamTraversal = intervals.is_empty()
        && HtsPath::new(&args.values("input")[0]).map_err(user)?.isBam();
    let shards = if emptyBamTraversal {
        Vec::new()
    } else {
        spark.getAlignments(&intervals, master)?
    };
    if args.get("use-nio") == Some("true") {
        crate::reads_spark_source::ReadsSparkSource::checkNioPath(
            args.get("input").ok_or("Missing reads")?,
        )?;
    }
    if let Some(input) = source.firstUnindexedSource() {
        // This walker requires intervals. Even -L unmapped gives Disq a
        // non-null traversal, so BAM index errors precede empty-shard reduction.
        crate::reads_spark_source::ReadsSparkSource::checkUnindexedInput(
            input, args.get("use-nio") == Some("true"),
        )?;
    }
    spark.getDownsamplingInfo(depth)?;
    let output = countOutput(args)?;
    validateOutputFiles(&[output])?;
    let metadata = SimpleSampleLocatableMetadata::fromParts(
        SimpleSampleMetadata::fromHeader(header)?,
        dict.clone(),
    );
    if emptyBamTraversal {
        // distributedCount emits one collector even from an empty partition.
        // Combining empty collectors preserves the sample and dictionary.
        if let Some((_, reference)) = backing {
            reference.close()?;
        }
        return AllelicCountCollector::new(metadata).getAllelicCounts()?.write(output);
    }
    let Some((path, mut reference)) = backing else {
        // Without a reference, getBases returns an empty array. The first
        // emitted locus accesses element zero in ReferenceContext.getBase.
        source.traverseIntervals(&intervals, false, filters, &mut (), |_, read| {
            if crate::read_walker_native::mapped(&read) {
                return Err(Failure(3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
                ));
            }
            Ok(())
        })?;
        spark.checkEmptyReadExtents(args)?;
        return AllelicCountCollector::new(metadata).getAllelicCounts()?.write(output);
    };
    let partial = spark.mapPartitions(
        args,
        path,
        &mut source,
        &mut reference,
        &shards,
        filters,
        resolved,
        || distributedCount(&metadata, minimumBaseQuality),
    )?;
    reference.close()?;
    let finalAllelicCountCollector = partial
        .into_iter()
        .map(CollectAllelicCounts::intoCollector)
        .reduce(combineAllelicCountCollectors)
        .ok_or_else(|| {
            Failure(
                3,
                "java.lang.UnsupportedOperationException: empty collection".into(),
            )
        })?;
    finalAllelicCountCollector.getAllelicCounts()?.write(output)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut specs = collect_allelic_counts::FIELDS
        .iter()
        .copied()
        .filter(|s| s.name != "disable-bam-index-caching")
        .collect::<Vec<_>>();
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    specs.push(Spec::new("bam-partition-size", "", false, false));
    specs.push(Spec::new("use-nio", "", true, false));
    specs.extend_from_slice(locus_walker_spark::FIELDS);
    report(runWithReadFilters(args, specs, run))
}

//! Local Spark-style allelic counting over a single coordinate-sorted input.
#![allow(non_snake_case)]
use crate::{
    allelic_count_collector_native::AllelicCountCollector,
    collect_allelic_counts::{
        self, CollectAllelicCounts, DEFAULT_MINIMUM_BASE_QUALITY, MINIMUM_BASE_QUALITY_LONG_NAME,
    },
    collect_read_counts::{getDefaultReadFilters, parseReadCountArguments},
    copy_number_argument_validation_utils::{integer, validateOutputFiles},
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    locus_walker_native::MAX_DEPTH_PER_SAMPLE_NAME,
    locus_walker_spark::{self, LocusWalkerSpark},
    read_walker_native::{library, ReadsPathDataSource},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::RequiredIntervalArgumentCollection,
    sequence_dictionary_utils::validateDictionaries,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    simple_sample_metadata::SimpleSampleMetadata,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{ffi::OsStr, path::Path, process::ExitCode};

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

fn processAlignments(args: &ParsedArguments, workers: usize, bounds: (i32, i32)) -> HtsResult<()> {
    let minimumBaseQuality = integer(
        args,
        MINIMUM_BASE_QUALITY_LONG_NAME,
        DEFAULT_MINIMUM_BASE_QUALITY,
    )?;
    if minimumBaseQuality < 0 {
        return Err(Failure(1,format!("Argument minimum-base-quality has a bad value: {minimumBaseQuality}. minimum allowed value 0")));
    }
    let depth = integer(args, MAX_DEPTH_PER_SAMPLE_NAME, 0)?;
    let spark = LocusWalkerSpark::new(args, integer(args, "read-shard-size", 10000)?, workers);
    let output = Path::new(args.get("output").ok_or("Missing output")?);
    let mut filters = getDefaultReadFilters(args, bounds)?;
    if args.values("input").len() != 1 {
        return Err(user(
            "Sorry, we only support a single reads input for for this spark tool.",
        ));
    }
    let spec = HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
    let path = spec.toPath().map_err(user)?;
    if !spec.isFasta() {
        // Spark validates the reference and CRAM compatibility first. Even
        // a valid two-bit reference is subsequently rejected by this
        // walker's FASTA-only addReferenceFilesForSpark step.
        crate::gatk_spark_tool::GATKSparkTool::initializeReference(&spec)?;
        let input = HtsPath::new(&args.values("input")[0]).map_err(user)?;
        crate::reads_spark_source::ReadsSparkSource::checkCramReference(&input, Some(path))?;
    }
    let mut reference = ReferenceContext::new(path)?;
    let mut source = ReadsPathDataSource::new(args, Some(path))?;
    if args.get("read-validation-stringency") == Some("STRICT") {
        source.prepare_packed_bam_queries();
    }
    let header = source.getHeader();
    let dict = header.getSequenceDictionary();
    let master = reference.getSequenceDictionary()?;
    let intervals = RequiredIntervalArgumentCollection::new(args).getIntervals(args, master)?;
    if args.get("disable-sequence-dictionary-validation") != Some("true") {
        validateDictionaries(
            "reference",
            &sequences(master)?,
            "reads",
            &sequences(dict)?,
            source.has_cram,
        )?;
    }
    let shards = spark.getAlignments(&intervals, master)?;
    spark.getDownsamplingInfo(depth)?;
    validateOutputFiles(&[output])?;
    let metadata = SimpleSampleLocatableMetadata::fromParts(
        SimpleSampleMetadata::fromHeader(header)?,
        dict.clone(),
    );
    let partial = spark.mapPartitions(
        args,
        path,
        &mut source,
        &mut reference,
        &shards,
        &mut filters,
        move |args| getDefaultReadFilters(args, bounds),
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

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut specs = collect_allelic_counts::FIELDS
        .iter()
        .copied()
        .filter(|s| s.name != "disable-bam-index-caching")
        .collect::<Vec<_>>();
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    specs.extend_from_slice(locus_walker_spark::FIELDS);
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    let Some((parsed, bounds)) = parseReadCountArguments("CollectAllelicCountsSpark", &specs, &raw)? else {
        return Ok(());
    };
    crate::command_line_program_native::checkTempDir(parsed.get("tmp-dir"))?;
    crate::spark_command_line_program::SparkCommandLineProgram::new("CollectAllelicCountsSpark", &parsed)
        .doWork(&parsed, |context| processAlignments(&parsed, context.workers, bounds))
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}

//! Shared standalone metrics collector ordering, provenance and traversal.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::getDateTimeForDisplay,
    failure::{Failure, HtsResult},
    gatk_spark_tool::GATKSparkTool,
    metrics_collector_spark::MetricsCollectorSpark,
    queryname_sam::getCommandLineWithSpecialArguments,
    read_walker_native::library::metrics::MetricsReadFilter,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricHistogramKey, MetricsFile, StringHeader},
    SAMRecord, SortOrder,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn getDefaultHeaders(
    tool: &str,
    args: &ParsedArguments,
    fields: &[(&str, Option<&str>)],
) -> HtsResult<[String; 2]> {
    // Barclay renders child @ArgumentCollection fields before the inherited
    // Spark fields, then command-line and enabled read-filter arguments.
    let mut declarations = fields.to_vec();
    declarations.extend([
        ("reference", None),
        ("input", None),
        ("read-index", None),
        ("read-validation-stringency", Some("SILENT")),
        ("intervals", None),
        ("exclude-intervals", None),
        ("interval-set-rule", Some("UNION")),
        ("interval-padding", Some("0")),
        ("interval-exclusion-padding", Some("0")),
        ("interval-merging-rule", Some("ALL")),
        ("bam-partition-size", Some("0")),
        ("use-nio", Some("false")),
        ("disable-sequence-dictionary-validation", Some("false")),
        ("add-output-vcf-command-line", Some("true")),
        ("sharded-output", Some("false")),
        ("output-shard-tmp-dir", None),
        ("num-reducers", Some("0")),
        ("create-output-bam-index", Some("true")),
        ("output-cram-version", Some("3.1")),
        ("create-output-bam-splitting-index", Some("true")),
        ("splitting-index-granularity", Some("4096")),
        ("create-output-variant-index", Some("true")),
        ("program-name", None),
        ("spark-master", Some("local[*]")),
    ]);
    let collector = matches!(
        tool,
        "CollectMultipleMetricsSpark" | "CollectQualityYieldMetricsSpark" | "CollectInsertSizeMetricsSpark"
    );
    let chart = matches!(tool, "CollectBaseDistributionByCycleSpark"
        | "MeanQualityByCycleSpark" | "QualityScoreDistributionSpark");
    if collector || chart {
        declarations.extend([("conf", None), ("spark-verbosity", None), ("tmp-dir", None)]);
    } else if tool == "MarkDuplicatesSpark" {
        declarations.push(("tmp-dir", None));
    }
    Ok([
        getCommandLineWithSpecialArguments(tool, args, &declarations, collector || chart || matches!(tool, "MarkDuplicatesSpark" | "ExampleCollectSingleMetricsSpark" | "ExampleCollectMultiMetricsSpark")),
        format!("Started on: {}", getDateTimeForDisplay()?),
    ])
}

pub(crate) fn filterNames(tool: &str) -> (&'static str, &'static str) {
    match tool {
        "CollectBaseDistributionByCycleSpark" => ("aligned-reads-only", "pf-reads-only"),
        _ => ("alignedReadsOnly", "pfReadsOnly"),
    }
}

// These three chart collectors add MetricsReadFilter after the standard
// plug-in filters. They work on unsorted reads and have no sort precondition.
pub(crate) fn collectCycleMetrics<K: MetricHistogramKey>(
    tool: &str,
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    mut addRead: impl FnMut(&SAMRecord) -> HtsResult<()>,
) -> HtsResult<MetricsFile<K>> {
    let (aligned, pf) = filterNames(tool);
    let filter = MetricsReadFilter::new(
        args.get(pf) == Some("true"),
        args.get(aligned) == Some("true"),
    );
    let mut options = vec![
        ("output", None),
        ("chart", None),
        (aligned, Some("false")),
        (pf, Some("false")),
    ];
    if tool == "QualityScoreDistributionSpark" {
        options.push(("includeNoCalls", Some("false")));
    }
    let mut file = MetricsFile::<K>::new();
    for header in getDefaultHeaders(tool, args, &options)? {
        file.addHeader(StringHeader::withValue(&header).map_err(|e| Failure(3, e.to_string()))?);
    }
    // These tools inherit requiresReads() == false. A missing -I passes
    // argument parsing and fails when makeReadFilter requests its header.
    let reads = ctx.reads.ok_or_else(|| {
        Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        )
    })?;
    reads.forEachRead(
        ctx.filters,
        ctx.intervals.as_deref(),
        ctx.unmapped,
        |read| {
            if filter.test_native(read) {
                addRead(read)?;
            }
            Ok(())
        },
    )?;
    Ok(file)
}

pub(crate) fn runTool<C: MetricsCollectorSpark>(
    tool: &str,
    mut ctx: GATKSparkTool,
    args: &ParsedArguments,
    inputArgs: C::Inputs,
    limit: Option<u64>,
    declarations: &[(&str, Option<&str>)],
) -> HtsResult<()> {
    let header = ctx.reads.as_ref().ok_or("Missing reads")?.getHeader();
    let inputName = args.get("input").ok_or("Missing reads")?;
    validateExpectedSortOrder(header.getSortOrder(), C::getExpectedSortOrder(), inputName)?;
    let mut collector = C::initialize(
        inputArgs,
        header,
        &getDefaultHeaders(tool, args, declarations)?,
    )?;
    let insert = tool == "CollectInsertSizeMetricsSpark";
    let mut results = crate::metrics_collector_spark::TaskResults::prepare(
        limit, &mut ctx, args, insert, false,
    )?;
    collector.collectMetrics(ctx, results.as_mut())?;
    if let Some(results) = results {
        results.check(insert)?;
    }
    collector.saveMetrics(inputName)
}

pub(crate) fn validateExpectedSortOrder(
    actual: SortOrder,
    expected: SortOrder,
    inputName: &str,
) -> HtsResult<()> {
    if expected != SortOrder::unsorted && actual != expected {
        return Err(user(format!(
            "Input \"{inputName}\" has sort order \"{}\" but \"{}\" is required.If you believe the file to be sorted correctly, use assume-sorted=true",
            actual.name(), expected.name()
        )));
    }
    Ok(())
}

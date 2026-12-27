//! Learn the recalibration table, then transform the original filtered reads.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::ApplyBQSRUniqueArgumentCollection,
    failure::{Failure, HtsResult},
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    join_reads_with_variants::JoinReadsWithVariants,
    read_walker_native::{sam::spark_filters, Filter},
    reads_spark_sink::{ReadsSparkSink, WriteArguments},
    reads_spark_source::ReadsSparkSource,
    recalibration_arguments::RecalibrationArgumentCollection,
    recalibration_report::RecalibrationReport,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn runTool(
    mut initialReads: GATKSparkTool,
    args: &ParsedArguments,
    mut settings: WriteArguments,
    bqsrArgs: RecalibrationArgumentCollection,
    applyBqsrArgs: ApplyBQSRUniqueArgumentCollection,
) -> HtsResult<()> {
    let input = args.get("input").ok_or("Missing reads")?;
    let reference =
        HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
    let path = reference.toPath().map_err(user)?;
    let sites = JoinReadsWithVariants::join(args.values("known-sites"))?;
    let source = initialReads.reads.as_mut().ok_or("Missing reads")?;
    if initialReads.intervals.is_some() && !source.hasIndex() {
        let uri = HtsPath::new(input)
            .map_err(user)?
            .getURI()
            .replacen("file:///", "file:/", 1);
        return Err(Failure(3,format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {uri}")));
    }
    // initialReads is not persisted in the Java pipeline. Traverse twice,
    // retaining the original read filters for the second pass. The six
    // additional training filters apply even with disabled default filters.
    let mut filters = spark_filters(args, &["WellformedReadFilter"])?;
    filters.extend(
        [
            Filter::MappingQualityNotZero,
            Filter::MappingQualityAvailable,
            Filter::Mapped,
            Filter::NotSecondaryAlignment,
            Filter::NotDuplicate,
            Filter::PassesVendorQualityCheck,
        ]
        .into_iter()
        .map(|f| (f, false)),
    );
    let filteredReads = GATKSparkTool {
        reads: Some(ReadsSparkSource::new(
            input,
            args,
            Some(path),
            initialReads.workers,
            bamPartitionSplitSize(args)?,
        )?),
        filters,
        intervals: initialReads.intervals.clone(),
        unmapped: initialReads.unmapped,
        workers: initialReads.workers,
        javaSerializer: initialReads.javaSerializer,
    };
    let report =
        crate::base_recalibrator_spark_fn::apply(filteredReads, path, sites, &bqsrArgs, args)?;
    let bqsrReport = RecalibrationReport::fromReport(report)?;
    let header = source.sharedHeader();
    crate::apply_bqsr_spark_fn::apply(
        source,
        bqsrReport,
        applyBqsrArgs.toApplyBQSRArgumentCollection(&bqsrArgs),
    )?;
    // The training branch allocates one RDD each for filter, join,
    // mapPartitions and treeAggregate. The sink accepts one input
    // partition, so treeAggregate needs no additional shuffle levels.
    // The range sampling seed for the final sort uses this lineage.
    settings.precedingRdds += 4;
    ReadsSparkSink::writeReads(initialReads, args, header, true, settings)
}

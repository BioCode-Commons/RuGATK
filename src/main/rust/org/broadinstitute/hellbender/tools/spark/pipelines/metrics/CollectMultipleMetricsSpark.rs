//! Built-in CollectMultipleMetricsSpark collectors. Keep one decoder
//! and independent collector state, with saves in the requested order.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::GATKSparkTool,
    insert_size_metrics_argument_collection::InsertSizeMetricsArgumentCollection,
    insert_size_metrics_collector::getDefaultReadFilters,
    insert_size_metrics_collector_spark::InsertSizeMetricsCollectorSpark,
    metric_accumulation_level_argument_collection::{
        MetricAccumulationLevelArgumentCollection, LEVEL,
    },
    metrics_argument_collection::{MetricsArgumentCollection, OUTPUT},
    metrics_collector_spark::MetricsCollectorSpark,
    metrics_collector_spark_tool::{getDefaultHeaders, validateExpectedSortOrder},
    quality_yield_metrics_argument_collection::QualityYieldMetricsArgumentCollection,
    quality_yield_metrics_collector_spark::QualityYieldMetricsCollectorSpark,
    read_walker_native::Filter,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMSequenceDictionary, SortOrder};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub(crate) const ARGUMENTS: [Spec<'static>; 4] = [
    Spec::new("assume-sorted", "AS", true, false),
    OUTPUT,
    LEVEL,
    Spec::new("collectors", "", false, true),
];

#[derive(Clone, Copy, PartialEq, Eq)]
enum SparkCollectors {
    CollectInsertSizeMetrics,
    CollectQualityYieldMetrics,
}
use SparkCollectors::*;

pub(crate) struct Selection {
    levels: MetricAccumulationLevelArgumentCollection,
    collectors: Vec<SparkCollectors>,
}

pub(crate) fn getCollectorsToRun(args: &ParsedArguments) -> HtsResult<Selection> {
    let levels = MetricAccumulationLevelArgumentCollection::new(args)?;
    let mut collectors = Vec::new();
    for name in args.values("collectors") {
        collectors.push(match name.as_str() {
            "CollectInsertSizeMetrics" => CollectInsertSizeMetrics,
            "CollectQualityYieldMetrics" => CollectQualityYieldMetrics,
            raw => return Err(Failure(1,format!(
                "Argument collectors has a bad value: {raw}. '{raw}' is not a valid value for SparkCollectors. Allowed values are Possible values: {{CollectInsertSizeMetrics, CollectQualityYieldMetrics}} "
            ))),
        });
    }
    if collectors.is_empty() {
        collectors.extend([CollectInsertSizeMetrics, CollectQualityYieldMetrics]);
    }
    Ok(Selection { levels, collectors })
}

enum Collector<'a> {
    Insert(InsertSizeMetricsCollectorSpark<'a>),
    Quality(QualityYieldMetricsCollectorSpark<'a>),
}

impl SparkCollectors {
    fn createCollector<'a>(
        self,
        insertPath: &'a str,
        qualityPath: &'a str,
        levels: &MetricAccumulationLevelArgumentCollection,
        header: &SAMFileHeader,
        headers: &[String],
    ) -> HtsResult<Collector<'a>> {
        match self {
            CollectInsertSizeMetrics => {
                let inputs = InsertSizeMetricsArgumentCollection {
                    base: MetricsArgumentCollection { output: insertPath },
                    histogramPlotFile: None,
                    producePlot: false,
                    tmp: None,
                    maxMADTolerance: 10.,
                    histogramWidth: None,
                    minimumPct: 0.05,
                    metricAccumulationLevel: levels.clone(),
                };
                Ok(Collector::Insert(
                    InsertSizeMetricsCollectorSpark::initialize(inputs, header, headers)?,
                ))
            }
            CollectQualityYieldMetrics => {
                let inputs = QualityYieldMetricsArgumentCollection {
                    base: MetricsArgumentCollection {
                        output: qualityPath,
                    },
                    useOriginalQualities: true,
                };
                Ok(Collector::Quality(
                    QualityYieldMetricsCollectorSpark::initialize(inputs, header, headers)?,
                ))
            }
        }
    }

    fn validateCollector(self, header: &SAMFileHeader) -> HtsResult<()> {
        // 4.7.0.0 passes false to ReadUtils.validateExpectedSortOrder
        // regardless of the parsed assume-sorted flag.
        let class = match self {
            CollectInsertSizeMetrics => 1,
            CollectQualityYieldMetrics => 2,
        };
        let source = format!("org.broadinstitute.hellbender.tools.spark.pipelines.metrics.CollectMultipleMetricsSpark$SparkCollectors${class}");
        validateExpectedSortOrder(header.getSortOrder(), SortOrder::coordinate, &source)
    }
}

fn acceptInsert(
    filters: &[(Filter, bool)],
    read: &SAMRecord,
    dict: &SAMSequenceDictionary,
) -> HtsResult<bool> {
    for (filter, _) in filters {
        if !filter.test(read, dict, false)? {
            return Ok(false);
        }
    }
    Ok(true)
}

pub(crate) fn runTool(
    mut ctx: GATKSparkTool,
    args: &ParsedArguments,
    selection: Selection,
    limit: Option<u64>,
) -> HtsResult<()> {
    let mut results = crate::metrics_collector_spark::TaskResults::prepare(
        limit, &mut ctx, args, selection.collectors.contains(&CollectInsertSizeMetrics), true,
    )?;
    let reads = ctx.reads.ok_or_else(||Failure(3,
        "java.lang.NullPointerException: Cannot invoke \"java.util.LinkedHashMap.keySet()\" because \"this.readInputs\" is null".into()))?;
    let header = reads.getHeader();
    let output = args.get("output").ok_or("Missing metrics output")?;
    let input = args.get("input").ok_or("Missing reads")?;
    let insertPath = format!("{output}.insertSizeMetrics.txt");
    let qualityPath = format!("{output}.qualityYieldMetrics.txt");
    let headers = getDefaultHeaders(
        "CollectMultipleMetricsSpark",
        args,
        &[
            ("assume-sorted", Some("true")),
            ("output", None),
            ("metric-accumulation-level", Some("ALL_READS")),
            ("collectors", None),
        ],
    )?;
    // The upstream tool validates plugin arguments but explicitly requests
    // getUnfilteredReads() and then applies each collector's own defaults.
    let mut filters = Vec::new();
    let dict = if selection.collectors.contains(&CollectInsertSizeMetrics) {
        for name in getDefaultReadFilters() {
            let mut filter = Filter::parse(name, args, 0, i32::MAX)?;
            filter.set_header(false)?;
            filters.push((filter, false));
        }
        Filter::combineInsertSizeFilters(&mut filters);
        Some(header.getSequenceDictionary().clone())
    } else {
        None
    };
    let mut collectors = Vec::new();
    let mut qualityCopies = 1;
    for provider in selection.collectors {
        // When every request is for quality, the options and destination
        // are identical. Validate each request but accumulate only once.
        if dict.is_none() && !collectors.is_empty() {
            provider.validateCollector(header)?;
            qualityCopies += 1;
            continue;
        }
        let collector = provider.createCollector(
            &insertPath,
            &qualityPath,
            &selection.levels,
            header,
            &headers,
        )?;
        provider.validateCollector(header)?;
        collectors.push(Ok(collector));
    }
    // Defer per-collector failures until that collector's turn to save.
    // Earlier files must survive e.g. an empty insert-size traversal.
    if let [Ok(Collector::Quality(quality))] = collectors.as_mut_slice() {
        // With no insert-size collector, use the same checked projection as
        // CollectQualityYieldMetricsSpark. A later read error still takes
        // precedence over a pending collector error.
        let mut result = Ok(());
        reads.forEachQuality(Vec::new(), ctx.intervals.as_deref(), ctx.unmapped, |view| {
            if result.is_ok() {
                result = quality.acceptQualityView(view);
            }
            Ok(())
        })?;
        result?;
    } else {
        reads.forEachRead(Vec::new(), ctx.intervals.as_deref(), ctx.unmapped, |read| {
            let selected = dict
                .as_ref()
                .map(|dict| acceptInsert(&filters, read, dict))
                .transpose()?;
            for state in &mut collectors {
                let result = match state {
                    Ok(Collector::Quality(q)) => q.acceptRecord(read),
                    Ok(Collector::Insert(i)) if selected == Some(true) => {
                        i.acceptRecordWithResults(read, results.as_mut())
                    }
                    _ => continue,
                };
                if let Err(e) = result {
                    *state = Err(e);
                }
            }
            Ok(())
        })?;
    }
    for state in collectors {
        let collector = state?;
        if let Some(result) = results.as_ref() {
            result.check(matches!(&collector, Collector::Insert(_)))?;
        }
        match collector {
            Collector::Insert(i) => i.saveMetrics(input)?,
            Collector::Quality(q) => q.saveMetricsCopies(qualityCopies)?,
        }
    }
    Ok(())
}

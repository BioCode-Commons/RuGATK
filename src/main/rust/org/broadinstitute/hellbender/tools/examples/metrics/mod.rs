//! Hidden examples using the native Spark metrics lifecycle.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::GATKSparkTool,
    read_walker_native::sam::sam_specs,
    spark_command_line_program::SparkCommandLineProgram,
};
use ruhtsjdk::htsjdk::samtools::metrics::{MetricsFile, StringHeader};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;
use std::{ffi::OsStr, process::ExitCode};
#[path = "multi/ExampleCollectMultiMetricsSpark.rs"]
mod multi;
#[path = "multi/ExampleMultiMetricsArgumentCollection.rs"]
mod multi_args;
#[path = "multi/ExampleMultiMetricsCollector.rs"]
mod multi_collector;
#[path = "multi/ExampleMultiMetrics.rs"]
mod multi_row;
#[path = "multi/ExampleMultiMetricsCollectorSpark.rs"]
mod multi_spark;
#[path = "single/ExampleCollectSingleMetricsSpark.rs"]
mod single;
#[path = "single/ExampleSingleMetricsArgumentCollection.rs"]
mod single_args;
#[path = "single/ExampleSingleMetrics.rs"]
mod single_row;
#[path = "single/ExampleSingleMetricsCollectorSpark.rs"]
mod single_spark;
#[path = "multi/PerUnitExampleMultiMetricsCollector.rs"]
mod unit;
#[path = "multi/PerUnitExampleMultiMetricsCollectorArgs.rs"]
mod unit_args;
fn metricsFile(headers: &[String]) -> HtsResult<MetricsFile<i32>> {
    let mut file = MetricsFile::<i32>::new();
    for h in headers {
        file.addHeader(StringHeader::withValue(h.as_str()).map_err(|e| Failure(3, e.to_string()))?);
    }
    Ok(file)
}
pub(crate) fn run_os(name: &str, argv: &[impl AsRef<OsStr>]) -> Option<ExitCode> {
    let is_multi = match name {
        multi::NAME => true,
        single::NAME => false,
        _ => return None,
    };
    if let Some(result) = crate::main_program::toolHelp(name, argv) {
        return Some(crate::variant_walker::native::report(result));
    }
    let mut specs = sam_specs(false, &[]);
    specs.retain(|s| {
        !matches!(
            s.name,
            "disable-bam-index-caching"
                | "add-output-sam-program-record"
                | "create-output-bam-md5"
                | "output"
        )
    });
    specs.insert(0, crate::metrics_argument_collection::OUTPUT);
    if is_multi {
        specs.push(crate::metric_accumulation_level_argument_collection::LEVEL);
    }
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    for spec in crate::reads_spark_sink::ARGUMENTS {
        if !specs.iter().any(|s| s.name == spec.name) {
            specs.push(spec);
        }
    }
    specs.extend([
        Spec::new(
            crate::spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME,
            "",
            false,
            false,
        ),
        Spec::new("bam-partition-size", "", false, false),
        Spec::new("use-nio", "", true, false),
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new("gatk-config-file", "", false, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
    ]);
    Some(crate::main_program::run_spark_example(
        name,
        argv,
        &specs,
        |args| {
            SparkCommandLineProgram::new(name, args).doWork(args, |context| {
                let ctx =
                    GATKSparkTool::initializeInputs(context, args, &["AllowAllReadsReadFilter"])?;
                if is_multi {
                    multi::runTool(ctx, args)
                } else {
                    single::runTool(ctx, args)
                }
            })
        },
    ))
}

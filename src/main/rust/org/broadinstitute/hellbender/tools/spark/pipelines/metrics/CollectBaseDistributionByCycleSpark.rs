#![allow(non_snake_case)]
use crate::{
    base_distribution_by_cycle_metrics::BaseDistributionByCycleMetrics,
    failure::{Failure, HtsResult},
    gatk_spark_tool::{CycleChart, GATKSparkTool},
    metrics_collector_spark_tool::collectCycleMetrics,
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, SAMRecord};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

#[derive(Default)]
struct HistogramGenerator {
    // Cycle zero is unused. First and second reads can have different lengths.
    firstReadTotalsByCycle: Vec<[i64; 5]>,
    secondReadTotalsByCycle: Vec<[i64; 5]>,
}

impl HistogramGenerator {
    fn baseToInt(base: u8) -> usize {
        match base {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 4,
        }
    }

    fn addRead(&mut self, read: &SAMRecord) -> HtsResult<()> {
        let Some(bases) = read
            .tryGetReadBases()
            .map_err(|e| Failure(3, e.to_string()))?
        else {
            return Ok(());
        };
        let reverse = read.getReadNegativeStrandFlag();
        let cycles = if read.getReadPairedFlag() && read.getFlags() & 0x80 != 0 {
            &mut self.secondReadTotalsByCycle
        } else {
            &mut self.firstReadTotalsByCycle
        };
        if cycles.len() <= bases.len() {
            cycles.resize(bases.len() + 1, [0; 5]);
        }
        for (i, &base) in bases.iter().enumerate() {
            let cycle = if reverse { bases.len() - i } else { i + 1 };
            let count = &mut cycles[cycle][Self::baseToInt(base)];
            *count = count.wrapping_add(1);
        }
        Ok(())
    }

    fn addToMetricsFile(&self, metrics: &mut MetricsFile<i32>) {
        let mut maxFirstReadCycles = 0i32;
        for (end, cycles) in [
            (1, &self.firstReadTotalsByCycle),
            (2, &self.secondReadTotalsByCycle),
        ] {
            for (i, counts) in cycles.iter().enumerate() {
                // Each base contributes to exactly one bucket. Accumulate
                // the denominator once per output cycle.
                let total = counts.iter().copied().fold(0i64, i64::wrapping_add);
                if total == 0 {
                    continue;
                }
                let cycle = if end == 1 {
                    maxFirstReadCycles = i as i32;
                    maxFirstReadCycles
                } else {
                    maxFirstReadCycles.wrapping_add(i as i32)
                };
                let [a, c, g, t, n] = counts.map(|x| 100.0 * x as f64 / total as f64);
                metrics.addMetric(
                    BaseDistributionByCycleMetrics {
                        READ_END: end,
                        CYCLE: cycle,
                        PCT_A: a,
                        PCT_C: c,
                        PCT_G: g,
                        PCT_T: t,
                        PCT_N: n,
                    }
                    .into(),
                );
            }
        }
    }
}

pub(crate) fn runTool(ctx: GATKSparkTool, args: &ParsedArguments) -> HtsResult<()> {
    let chart = ctx.cycleChart(args);
    let mut result = HistogramGenerator::default();
    let mut metrics = collectCycleMetrics("CollectBaseDistributionByCycleSpark", ctx, args, |r| {
        result.addRead(r)
    })?;
    result.addToMetricsFile(&mut metrics);
    CycleChart::saveResults(chart, &metrics, args, "baseDistributionByCycle.R", include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/spark/pipelines/metrics/baseDistributionByCycle.R"
    )))
}

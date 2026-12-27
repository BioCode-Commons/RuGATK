#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::{CycleChart, GATKSparkTool},
    metrics_collector_spark_tool::collectCycleMetrics,
};
use ruhtsjdk::htsjdk::samtools::{util::Histogram, SAMRecord};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

#[derive(Default)]
struct HistogramGenerator {
    firstRead: Vec<(f64, i64)>,
    secondRead: Vec<(f64, i64)>,
}

impl HistogramGenerator {
    fn addRead(&mut self, read: &SAMRecord, quals: &[u8]) {
        let reverse = read.getReadNegativeStrandFlag();
        let cycles = if read.getReadPairedFlag() && read.getFlags() & 0x80 != 0 {
            &mut self.secondRead
        } else {
            &mut self.firstRead
        };
        if cycles.len() <= quals.len() {
            cycles.resize(quals.len() + 1, (0., 0));
        }
        for (i, &q) in quals.iter().enumerate() {
            let cycle = if reverse { quals.len() - i } else { i + 1 };
            let (total, count) = &mut cycles[cycle];
            *total += f64::from(q as i8);
            *count = count.wrapping_add(1);
        }
    }

    fn isEmpty(&self) -> bool {
        self.firstRead.is_empty() && self.secondRead.is_empty()
    }

    fn getMeanQualityHistogram(&self, label: &str) -> Histogram<i32> {
        let mut meanQualities = Histogram::withLabels("CYCLE", label);
        let mut firstReadLength = 0i32;
        // The original first-read test uses the total, whereas the second
        // read is emitted for every nonempty cycle, including zero scores.
        for (cycle, &(total, count)) in self.firstRead.iter().enumerate() {
            if total > 0.0 {
                firstReadLength = cycle as i32;
                meanQualities.incrementBy(firstReadLength, total / count as f64);
            }
        }
        for (i, &(total, count)) in self.secondRead.iter().enumerate() {
            if count > 0 {
                meanQualities
                    .incrementBy(firstReadLength.wrapping_add(i as i32), total / count as f64);
            }
        }
        meanQualities
    }
}

#[derive(Default)]
struct HistogramGeneratorPair {
    useQuals: HistogramGenerator,
    useOrigQuals: HistogramGenerator,
}

impl HistogramGeneratorPair {
    fn addRead(&mut self, read: &SAMRecord) -> HtsResult<()> {
        if let Some(q) = read
            .tryGetBaseQualities()
            .map_err(|e| Failure(3, e.to_string()))?
        {
            self.useQuals.addRead(read, q);
        }
        if let Some(oq) = read
            .getOriginalBaseQualities()
            .map_err(|e| Failure(3, e.to_string()))?
        {
            self.useOrigQuals.addRead(read, &oq);
        }
        Ok(())
    }
}

pub(crate) fn runTool(ctx: GATKSparkTool, args: &ParsedArguments) -> HtsResult<()> {
    let chart = ctx.cycleChart(args);
    let mut pair = HistogramGeneratorPair::default();
    let mut metrics =
        collectCycleMetrics("MeanQualityByCycleSpark", ctx, args, |r| pair.addRead(r))?;
    metrics.addHistogram(pair.useQuals.getMeanQualityHistogram("MEAN_QUALITY"));
    if !pair.useOrigQuals.isEmpty() {
        metrics.addHistogram(
            pair.useOrigQuals
                .getMeanQualityHistogram("MEAN_ORIGINAL_QUALITY"),
        );
    }
    CycleChart::saveResults(chart, &metrics, args, "meanQualityByCycle.R", include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/spark/pipelines/metrics/meanQualityByCycle.R"
    )))
}

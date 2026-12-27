//! QualityScoreDistributionSpark. Byte is the Java histogram's type in the
//! file, even though the set of quality scores also fits in an integer.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::{CycleChart, GATKSparkTool},
    metrics_collector_spark_tool::collectCycleMetrics,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricHistogramKey, MetricsFile},
    util::{FormatUtil, Histogram, HistogramKey, SequenceUtil},
    SAMRecord,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

#[derive(Clone)]
struct Byte(i8);

impl HistogramKey for Byte {
    fn histogramCompare(&self, other: &Self) -> i32 {
        self.0.histogramCompare(&other.0)
    }
    fn histogramHashCode(&self) -> i32 {
        self.0.histogramHashCode()
    }
    fn histogramText(&self) -> String {
        self.0.histogramText()
    }
    fn histogramNumber(&self) -> Option<f64> {
        self.0.histogramNumber()
    }
}

impl MetricHistogramKey for Byte {
    fn className() -> &'static str {
        "java.lang.Byte"
    }
    fn parseKey(formatter: &FormatUtil, value: &str) -> Result<Self, String> {
        i8::try_from(formatter.parseInt(value)?)
            .map(Self)
            .map_err(|_| format!("Value out of range. Value:\"{value}\" Radix:10"))
    }
}

const MAX_BASE_QUALITY: usize = 127;
type Distribution = [i64; MAX_BASE_QUALITY + 1];
struct Counts {
    qCounts: Distribution,
    oqCounts: Distribution,
    includeNoCalls: bool,
}

fn increment(values: &mut Distribution, quality: u8) -> HtsResult<()> {
    let bin = values.get_mut(usize::from(quality)).ok_or_else(|| {
        Failure(
            3,
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {} out of bounds for length 128",
                quality as i8
            ),
        )
    })?;
    *bin = bin.wrapping_add(1);
    Ok(())
}

impl Counts {
    fn addRead(&mut self, read: &SAMRecord) -> HtsResult<()> {
        let bases = read
            .tryGetReadBases()
            .map_err(|e| Failure(3, e.to_string()))?
            .unwrap_or_default();
        let quals = read
            .tryGetBaseQualities()
            .map_err(|e| Failure(3, e.to_string()))?
            .unwrap_or_default();
        let oq = read
            .getOriginalBaseQualities()
            .map_err(|e| Failure(3, e.to_string()))?;
        let at = |slice: &[u8], i: usize| {
            slice.get(i).copied().ok_or_else(||Failure(3,format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",slice.len()
        )))
        };
        for (i, &q) in quals.iter().enumerate() {
            if self.includeNoCalls || !SequenceUtil::isNoCall(at(bases, i)?) {
                increment(&mut self.qCounts, q)?;
                if let Some(original) = oq.as_deref() {
                    increment(&mut self.oqCounts, at(original, i)?)?;
                }
            }
        }
        Ok(())
    }

    fn makeMetrics(&self, metrics: &mut MetricsFile<Byte>) {
        let mut qHisto = Histogram::<Byte>::withLabels("QUALITY", "COUNT_OF_Q");
        let mut oqHisto = Histogram::<Byte>::withLabels("QUALITY", "COUNT_OF_OQ");
        for i in 0..=MAX_BASE_QUALITY {
            if self.qCounts[i] > 0 {
                qHisto.incrementBy(Byte(i as i8), self.qCounts[i] as f64);
            }
            if self.oqCounts[i] > 0 {
                oqHisto.incrementBy(Byte(i as i8), self.oqCounts[i] as f64);
            }
        }
        metrics.addHistogram(qHisto);
        if !oqHisto.isEmpty() {
            metrics.addHistogram(oqHisto);
        }
    }
}

pub(crate) fn runTool(ctx: GATKSparkTool, args: &ParsedArguments) -> HtsResult<()> {
    let chart = ctx.cycleChart(args);
    let mut result = Counts {
        qCounts: [0; MAX_BASE_QUALITY + 1],
        oqCounts: [0; MAX_BASE_QUALITY + 1],
        includeNoCalls: args.get("includeNoCalls") == Some("true"),
    };
    let mut metrics = collectCycleMetrics("QualityScoreDistributionSpark", ctx, args, |r| {
        result.addRead(r)
    })?;
    result.makeMetrics(&mut metrics);
    CycleChart::saveResults(chart, &metrics, args, "qualityScoreDistribution.R", include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/spark/pipelines/metrics/qualityScoreDistribution.R"
    )))
}

//! Single sample / library / read-group insert-size accumulation.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    insert_size_metrics::InsertSizeMetrics,
    insert_size_metrics_collector_args::InsertSizeMetricsCollectorArgs,
    multi_level_metrics::MultiLevelMetrics,
    per_unit_metric_collector::PerUnitMetricCollector,
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, util::Histogram, PairOrientation};

use PairOrientation::{FR, RF, TANDEM};

pub(crate) struct PerUnitInsertSizeMetricsCollector {
    level: MultiLevelMetrics,
    histograms: [Histogram<i32>; 3],
    shortFr: Option<Box<[f64; 512]>>,
    minimumPct: f64,
    histogramWidth: Option<i32>,
    deviations: f64,
}

impl PerUnitInsertSizeMetricsCollector {
    pub(crate) fn new(
        level: MultiLevelMetrics,
        minimumPct: f64,
        deviations: f64,
        histogramWidth: Option<i32>,
    ) -> Self {
        let prefix = level
            .READ_GROUP
            .as_deref()
            .or(level.LIBRARY.as_deref())
            .or(level.SAMPLE.as_deref())
            .unwrap_or("All_Reads");
        let histograms = ["fr_count", "tandem_count", "rf_count"]
            .map(|suffix| Histogram::withLabels("insert_size", format!("{prefix}.{suffix}")));
        Self {
            level,
            histograms,
            shortFr: None,
            minimumPct,
            histogramWidth,
            deviations,
        }
    }

    fn widths(
        histogram: &Histogram<i32>,
        total: f64,
        median: f64,
        min: f64,
        max: f64,
    ) -> [i32; 10] {
        let mut widths = [0; 10];
        let (mut low, mut high, mut covered) = (median, median, 0.);
        // Properly paired reads normally give a dense interval around the
        // median. Discordant pairs can instead span hundreds of millions
        // of empty positions. For positive, non-saturating keys both casts
        // to int use floor while the endpoint can still hit a bin, so the
        // only radii that can change coverage are |key - floor(median)|.
        // At zero or an int limit the same bin can occur twice. Preserve
        // the original unit steps for those histograms.
        let center = median as i32;
        let sparse =
            min > 0. && max < f64::from(i32::MAX) && max - min > 4. * f64::from(histogram.size());
        let mut left = histogram
            .keySet()
            .rev()
            .copied()
            .filter(|&k| k <= center)
            .map(|k| center - k)
            .peekable();
        let mut right = histogram
            .keySet()
            .copied()
            .filter(|&k| k > center)
            .map(|k| k - center)
            .peekable();
        // Walk outward from the (possibly half-integral) median. Java
        // truncates each endpoint to int while looking up the two bins.
        while low >= min || high <= max {
            if sparse {
                let l = left.peek().copied().unwrap_or(i32::MAX);
                let r = right.peek().copied().unwrap_or(i32::MAX);
                let radius = l.min(r);
                if radius == i32::MAX {
                    break;
                }
                if l == radius {
                    left.next();
                }
                if r == radius {
                    right.next();
                }
                low = median - f64::from(radius);
                high = median + f64::from(radius);
                if low < min && high > max {
                    break;
                }
            }
            if let Some(bin) = histogram.get(&(low as i32)) {
                covered += bin.getValue();
            }
            if low != high {
                if let Some(bin) = histogram.get(&(high as i32)) {
                    covered += bin.getValue();
                }
            }
            let percentCovered = covered / total;
            let distance = ((high - low) as i32).wrapping_add(1);
            for (slot, threshold) in widths
                .iter_mut()
                .zip([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.99])
            {
                if *slot == 0 && percentCovered >= threshold {
                    *slot = distance;
                }
            }
            if widths[9] != 0 {
                break;
            }
            low -= 1.;
            high += 1.;
        }
        widths
    }
}

impl PerUnitMetricCollector for PerUnitInsertSizeMetricsCollector {
    type Args<'r> = InsertSizeMetricsCollectorArgs;
    type Key = i32;

    fn acceptRecord(&mut self, args: &Self::Args<'_>) {
        let index = match args.getPairOrientation() {
            FR => 0,
            TANDEM => 1,
            RF => 2,
        };
        let length = args.getInsertSize();
        // Common FR lengths can use a direct index. Negative values (including
        // abs(MIN_VALUE)) and larger lengths keep their original signed keys.
        if index == 0 && (length as usize) < 512 {
            let counts = self.shortFr.get_or_insert_with(|| Box::new([0.; 512]));
            counts[length as usize] += 1.;
        } else {
            self.histograms[index].increment(length);
        }
    }

    fn addMetricsToFile(mut self, file: &mut MetricsFile<i32>) -> HtsResult<()> {
        let internal = |error: String| Failure(3, error);
        // Each key is incremented in one place only. Transfer nonempty bins
        // before any ordered traversal, preserving f64 increments and zero gaps.
        if let Some(counts) = self.shortFr.take() {
            for (length, &count) in counts.iter().enumerate() {
                if count != 0. {
                    self.histograms[0].incrementBy(length as i32, count);
                }
            }
        }
        let counts = self.histograms.each_ref().map(Histogram::getCount);
        let totalInserts = counts.iter().sum::<f64>();
        for ((orientation, mut histogram), total) in [FR, TANDEM, RF]
            .into_iter()
            .zip(self.histograms)
            .zip(counts)
        {
            if !(total > totalInserts * self.minimumPct) {
                continue;
            }
            // A negative minimumPct can admit an empty category. Java's
            // first access is Histogram.getMax() on a null lastEntry().
            let max = histogram
                .getMax()
                .map_err(|e| Failure(3, format!("java.lang.NullPointerException: {e}")))?;
            let min = histogram.getMin().map_err(internal)?;
            let median = histogram.getMedian().map_err(internal)?;
            let deviation = histogram.getMedianAbsoluteDeviation().map_err(internal)?;
            let widths = Self::widths(&histogram, total, median, min, max);
            // The width computed for the first accepted orientation is
            // retained for the remaining orientations of this unit.
            let width = *self
                .histogramWidth
                .get_or_insert_with(|| (median + self.deviations * deviation) as i32);
            histogram.trimByWidth(width).map_err(internal)?;
            let metrics = InsertSizeMetrics {
                MEDIAN_INSERT_SIZE: median,
                MEDIAN_ABSOLUTE_DEVIATION: deviation,
                MIN_INSERT_SIZE: min as i32,
                MAX_INSERT_SIZE: max as i32,
                MEAN_INSERT_SIZE: histogram.getMean().map_err(internal)?,
                STANDARD_DEVIATION: histogram.getStandardDeviation().map_err(internal)?,
                READ_PAIRS: total as i64,
                PAIR_ORIENTATION: orientation,
                widths,
            };
            file.addHistogram(histogram);
            file.addMetric(metrics.fields(&self.level));
        }
        Ok(())
    }
}

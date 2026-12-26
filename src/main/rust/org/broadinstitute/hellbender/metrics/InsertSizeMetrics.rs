#![allow(non_snake_case)]
use crate::multi_level_metrics::MultiLevelMetrics;
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricField},
    util::FormatValue,
    PairOrientation,
};

pub(crate) struct InsertSizeMetrics {
    pub(crate) MEDIAN_INSERT_SIZE: f64,
    pub(crate) MEDIAN_ABSOLUTE_DEVIATION: f64,
    pub(crate) MIN_INSERT_SIZE: i32,
    pub(crate) MAX_INSERT_SIZE: i32,
    pub(crate) MEAN_INSERT_SIZE: f64,
    pub(crate) STANDARD_DEVIATION: f64,
    pub(crate) READ_PAIRS: i64,
    pub(crate) PAIR_ORIENTATION: PairOrientation,
    pub(crate) widths: [i32; 10],
}

impl InsertSizeMetrics {
    pub(crate) fn fields(self, level: &MultiLevelMetrics) -> MetricBase {
        let mut fields = vec![
            MetricField::new("MEDIAN_INSERT_SIZE", self.MEDIAN_INSERT_SIZE),
            MetricField::new("MEDIAN_ABSOLUTE_DEVIATION", self.MEDIAN_ABSOLUTE_DEVIATION),
            MetricField::new("MIN_INSERT_SIZE", self.MIN_INSERT_SIZE),
            MetricField::new("MAX_INSERT_SIZE", self.MAX_INSERT_SIZE),
            MetricField::new("MEAN_INSERT_SIZE", self.MEAN_INSERT_SIZE),
            MetricField::new("STANDARD_DEVIATION", self.STANDARD_DEVIATION),
            MetricField::new("READ_PAIRS", self.READ_PAIRS),
            MetricField::new(
                "PAIR_ORIENTATION",
                FormatValue::Enum(self.PAIR_ORIENTATION.name().to_owned()),
            ),
        ];
        for (pct, width) in [10, 20, 30, 40, 50, 60, 70, 80, 90, 99]
            .into_iter()
            .zip(self.widths)
        {
            fields.push(MetricField::new(format!("WIDTH_OF_{pct}_PERCENT"), width));
        }
        MetricBase::withInheritedFields(
            "org.broadinstitute.hellbender.metrics.InsertSizeMetrics",
            fields,
            level.fields(),
        )
    }
}

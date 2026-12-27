#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    metric_accumulation_level_argument_collection::{
        MetricAccumulationLevelArgumentCollection, LEVEL,
    },
    metrics_argument_collection::{MetricsArgumentCollection, OUTPUT},
};
use ruhtsjdk::htsjdk::samtools::util::FormatUtil;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

pub(crate) const ARGUMENTS: [Spec<'static>; 7] = [
    Spec::new("histogram-plot-file", "H", false, false).required(),
    Spec::new("histogram-plot-deviations-tolerance", "TOL", false, false),
    Spec::new("width", "W", false, false),
    Spec::new("min-category-reads-percentage", "M", false, false),
    Spec::new("produce-plot", "", true, false),
    LEVEL,
    OUTPUT,
];

pub(crate) struct InsertSizeMetricsArgumentCollection<'a> {
    pub(crate) base: MetricsArgumentCollection<'a>,
    pub(crate) histogramPlotFile: Option<&'a str>,
    pub(crate) producePlot: bool,
    pub(crate) tmp: Option<&'a std::path::Path>,
    pub(crate) maxMADTolerance: f64,
    pub(crate) histogramWidth: Option<i32>,
    pub(crate) minimumPct: f32,
    pub(crate) metricAccumulationLevel: MetricAccumulationLevelArgumentCollection,
}

impl<'a> InsertSizeMetricsArgumentCollection<'a> {
    pub(crate) fn new(args: &'a ParsedArguments) -> HtsResult<Self> {
        let bad = |key: &str, raw: &str, class: &str| {
            Failure(1,format!(
            "Argument {key} has a bad value: {raw}. Failure constructing '{class}' from the string '{raw}'."
        ))
        };
        let fmt = FormatUtil::new();
        let tolerance = "histogram-plot-deviations-tolerance";
        let maxMADTolerance = args
            .get(tolerance)
            .map(|raw| {
                fmt.parseDouble(raw)
                    .map_err(|_| bad(tolerance, raw, "Double"))
            })
            .transpose()?
            .unwrap_or(10.);
        let histogramWidth = args
            .get("width")
            .map(|raw| parseInt(&JStr::from(raw)).map_err(|_| bad("width", raw, "Integer")))
            .transpose()?;
        let pct = "min-category-reads-percentage";
        let minimumPct = args
            .get(pct)
            .map(|raw| fmt.parseFloat(raw).map_err(|_| bad(pct, raw, "Float")))
            .transpose()?
            .unwrap_or(0.05);
        let metricAccumulationLevel = MetricAccumulationLevelArgumentCollection::new(args)?;
        Ok(Self {
            base: MetricsArgumentCollection::new(args)?,
            histogramPlotFile: args.get("histogram-plot-file"),
            producePlot: args.get("produce-plot") == Some("true"),
            tmp: args.get("tmp-dir").map(std::path::Path::new),
            maxMADTolerance,
            histogramWidth,
            minimumPct,
            metricAccumulationLevel,
        })
    }
}

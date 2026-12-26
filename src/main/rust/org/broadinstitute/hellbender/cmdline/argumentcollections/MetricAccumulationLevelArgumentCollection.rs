#![allow(non_snake_case)]
use crate::{failure::HtsResult, metric_accumulation_level::MetricAccumulationLevel};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
use std::collections::BTreeSet;

pub(crate) const LEVEL: ArgumentSpec<'static> =
    ArgumentSpec::new("metric-accumulation-level", "LEVEL", false, true);

#[derive(Clone)]
pub(crate) struct MetricAccumulationLevelArgumentCollection {
    pub(crate) accumulationLevels: BTreeSet<MetricAccumulationLevel>,
}

impl MetricAccumulationLevelArgumentCollection {
    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        let mut accumulationLevels = BTreeSet::new();
        for raw in args.values(LEVEL.name) {
            accumulationLevels.insert(MetricAccumulationLevel::parse(raw)?);
        }
        if !args.has(LEVEL.name) {
            accumulationLevels.insert(MetricAccumulationLevel::ALL_READS);
        }
        Ok(Self { accumulationLevels })
    }
}

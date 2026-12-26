#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    metrics_argument_collection::{MetricsArgumentCollection, OUTPUT},
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

pub(crate) const ARGUMENTS: [ArgumentSpec<'static>; 2] = [
    ArgumentSpec::new("use-original-qualities", "OQ", true, false),
    OUTPUT,
];

pub(crate) struct QualityYieldMetricsArgumentCollection<'a> {
    pub(crate) base: MetricsArgumentCollection<'a>,
    pub(crate) useOriginalQualities: bool,
}

impl<'a> QualityYieldMetricsArgumentCollection<'a> {
    pub(crate) fn new(args: &'a ParsedArguments) -> HtsResult<Self> {
        Ok(Self {
            base: MetricsArgumentCollection::new(args)?,
            useOriginalQualities: args.get("use-original-qualities") != Some("false"),
        })
    }
}

//! Shared command-line input for a standalone metrics collector.
use crate::failure::HtsResult;
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

pub(crate) const OUTPUT: ArgumentSpec<'static> =
    ArgumentSpec::new("output", "O", false, false).required();

pub(crate) struct MetricsArgumentCollection<'a> {
    pub(crate) output: &'a str,
}

impl<'a> MetricsArgumentCollection<'a> {
    pub(crate) fn new(args: &'a ParsedArguments) -> HtsResult<Self> {
        Ok(Self {
            output: args.get("output").ok_or("Missing metrics output")?,
        })
    }
}

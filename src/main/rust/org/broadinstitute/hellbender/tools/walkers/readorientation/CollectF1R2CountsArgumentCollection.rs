//! Filters and coverage cap from CollectF1R2CountsArgumentCollection.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::integer, f1r2_filter_constants::DEFAULT_MAX_DEPTH,
    failure::HtsResult,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

#[derive(Clone,Copy)]
pub(crate) struct CollectF1R2CountsArgumentCollection {
    pub(crate) minMedianMapQual: i32,
    pub(crate) minBaseQuality: i32,
    pub(crate) maxDepth: i32,
}

impl CollectF1R2CountsArgumentCollection {
    pub(crate) const OPTIONS: [Spec<'static>; 3] = [
        Spec::new("f1r2-median-mq", "", false, false),
        Spec::new("f1r2-min-bq", "", false, false),
        Spec::new("f1r2-max-depth", "", false, false),
    ];

    pub(crate) fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            minMedianMapQual: integer(args, "f1r2-median-mq", 50)?,
            minBaseQuality: integer(args, "f1r2-min-bq", 20)?,
            maxDepth: integer(args, "f1r2-max-depth", DEFAULT_MAX_DEPTH)?,
        })
    }
}

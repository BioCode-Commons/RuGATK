//! CountVariantsSpark has no read-filter plugin descriptors.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_spark_tool::GATKSparkTool, variants_spark_source::VariantsSparkSource,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn runTool(ctx: GATKSparkTool, args: &ParsedArguments) -> HtsResult<i64> {
    let input = args.get("variant").ok_or("Missing input variant")?;
    VariantsSparkSource::getParallelVariantContexts(input, ctx.intervals.as_deref())
}

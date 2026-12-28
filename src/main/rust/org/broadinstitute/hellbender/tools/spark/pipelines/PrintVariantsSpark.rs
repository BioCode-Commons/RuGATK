//! PrintVariantsSpark preserves its driving VCF header and shard order.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, variant_walker_spark::VariantWalkerSpark,
    variants_spark_sink::VariantsSparkSink,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn processVariants(
    walker: &mut VariantWalkerSpark,
    args: &ParsedArguments,
    mask: Option<&str>,
) -> HtsResult<()> {
    let output = args.get("output").ok_or("Missing output")?;
    let index = args.get("create-output-variant-index") != Some("false");
    let useJdkDeflater = args.get("use-jdk-deflater") == Some("true");
    let header = walker.getHeaderForVariants().clone();
    VariantsSparkSink::writeVariants(output, walker, &header, index, mask, useJdkDeflater)
}

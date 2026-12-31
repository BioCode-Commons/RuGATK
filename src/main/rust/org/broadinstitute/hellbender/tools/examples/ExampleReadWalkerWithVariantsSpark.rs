//! Share feature loading and source grouping with ExampleReadWalkerWithVariants.
use super::{spark, variants::VariantSources, write_read};
use crate::{
    failure::HtsResult, gatk_path::GATKPath, gatk_spark_tool::GATKSparkTool,
    non_checksum_local_file_system::OutputPermissions, reference_context_native::ReferenceContext,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
pub(super) fn run(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    permissions: OutputPermissions,
    reference: Option<ReferenceContext>,
) -> HtsResult<()> {
    let reads = ctx.reads.as_ref().ok_or("Missing reads")?;
    let temp = GATKPath::fromArguments(args, "tmp-dir")?;
    let mut variants = VariantSources::open(
        args,
        temp.as_ref().map(GATKPath::toPath).transpose()?,
        reads.getHeader(),
        reads.isCram,
        reference
            .as_ref()
            .map(ReferenceContext::getSequenceDictionary)
            .transpose()?,
    )?;
    let result = spark::save(ctx, args, permissions, |out, read| {
        write_read(out, read, format_args!("Read"))?;
        variants.write(out, read)
    });
    let result = result.and(variants.close());
    if let Some(r) = reference {
        result.and(r.close())
    } else {
        result
    }
}

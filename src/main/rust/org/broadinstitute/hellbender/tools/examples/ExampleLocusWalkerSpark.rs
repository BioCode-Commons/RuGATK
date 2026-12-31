//! Spark's text writer adds the same blank separator as the local example.
use super::{FeatureDataSource, HtsResult, ParsedArguments};
use crate::gatk_spark_tool::GATKSparkTool;
pub(super) fn run(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    variants: &mut [FeatureDataSource],
    permissions: crate::non_checksum_local_file_system::OutputPermissions,
) -> HtsResult<()> {
    crate::pileup_spark::processRows(
        ctx,
        args,
        permissions,
        Some(&mut |line, context| {
            line.clear();
            super::locus::write_locus(line, variants, context)
        }),
    )
}

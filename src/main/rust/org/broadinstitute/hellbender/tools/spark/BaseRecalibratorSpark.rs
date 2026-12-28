//! First pass of base-quality recalibration over a local Spark read source.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_spark_tool::{createFile, GATKSparkTool},
    join_reads_with_variants::JoinReadsWithVariants,
    recalibration_arguments::RecalibrationArgumentCollection,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::io::{BufWriter, Write};
pub(crate) const ARGUMENTS: [Spec<'static>; 1] =
    [Spec::new("known-sites", "", false, true).required()];
pub(crate) fn getDefaultReadFilters() -> &'static [&'static str] {
    crate::base_recalibrator::native::getStandardBQSRReadFilterList()
}
pub(crate) fn runTool(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    options: RecalibrationArgumentCollection,
) -> HtsResult<()> {
    let reference =
        HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
    let sites = JoinReadsWithVariants::join(args.values("known-sites"))?;
    ctx.reads.as_ref().ok_or("Missing reads")?
        .checkIntervalIndex(args, ctx.intervals.as_deref())?;
    let report = crate::base_recalibrator_spark_fn::apply(
        ctx,
        reference.toPath().map_err(user)?,
        sites,
        &options,
        args,
    )?;
    let mut out = BufWriter::new(createFile(args.get("output").ok_or("Missing output")?)?);
    report
        .print(&mut out)
        .and_then(|_| out.flush())
        .map_err(user)
}

#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    sv_read_filter::SVReadFilter,
    sv_read_metadata::ReadMetadata,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn partitionLayout(
    ctx: &GATKSparkTool,
    args: &ParsedArguments,
) -> HtsResult<((u64, usize), Option<u64>)> {
    let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
    if ctx.intervals.is_some() && !ctx.reads.as_ref().ok_or("Missing reads")?.hasIndex() {
        let uri = input.getURI().replacen("file:///", "file:/", 1);
        return Err(Failure(3,format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {uri}")));
    }
    let length = input
        .toPath()
        .map_err(user)?
        .metadata()
        .map_err(user)?
        .len();
    let split = bamPartitionSplitSize(args)?;
    let (maximum, count) = crate::reads_spark_source::ReadsSparkSource::bamPartitionLayout(
        length,
        split,
        args.get("use-nio") == Some("true"),
    );
    let bam = input.toPath().map_err(user)?.extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("bam"));
    if count > 1 && !bam {
        return Err(Failure(
            69,
            "Multiple SV metadata partitions require a BAM file.".into(),
        ));
    }
    Ok(((maximum, count), bam.then_some(length)))
}

pub(crate) fn runTool(ctx: GATKSparkTool, args: &ParsedArguments) -> HtsResult<()> {
    let (layout, _) = partitionLayout(&ctx, args)?;
    let metadata = ReadMetadata::new(ctx, &SVReadFilter(Default::default()), 10_000, layout)?;
    if args.get("write-as-binary") == Some("true") {
        return metadata.writeBinary(args.get("output").ok_or("Missing output")?);
    }
    metadata.writeMetadata(args.get("output").ok_or("Missing output")?)
}

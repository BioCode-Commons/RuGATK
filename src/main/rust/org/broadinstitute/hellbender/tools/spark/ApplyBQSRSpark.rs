//! Apply the supplied GATK report while streaming Spark reads into the sink.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_arguments::ApplyBQSRArgumentCollection,
    failure::HtsResult,
    gatk_spark_tool::GATKSparkTool,
    reads_spark_sink::{ReadsSparkSink, WriteArguments},
    recalibration_report::RecalibrationReport,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
pub(crate) const ARGUMENTS: [Spec<'static>; 1] =
    [Spec::new("bqsr-recal-file", "bqsr", false, false).required()];
pub(crate) fn runTool(
    mut ctx: GATKSparkTool,
    args: &ParsedArguments,
    settings: WriteArguments,
    options: ApplyBQSRArgumentCollection,
) -> HtsResult<()> {
    let source = ctx.reads.as_mut().ok_or("Missing reads")?;
    if ctx.intervals.is_some() && !source.hasIndex() {
        use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
        let path = HtsPath::new(args.get("input").ok_or("Missing reads")?)
            .map_err(crate::variant_walker::native::user)?;
        let uri = path.getURI().replacen("file:///", "file:/", 1);
        return Err(crate::failure::Failure(3,format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {uri}")));
    }
    let table = args
        .get("bqsr-recal-file")
        .ok_or("Missing recalibration table")?;
    let bytes = crate::extract_original_alignment_records_by_name_spark::readNameFile(table)?;
    let report = RecalibrationReport::new(&bytes)?;
    let header = source.sharedHeader();
    crate::apply_bqsr_spark_fn::apply(source, report, options)?;
    ReadsSparkSink::writeReads(ctx, args, header, true, settings)
}

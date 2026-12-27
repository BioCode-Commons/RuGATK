//! Local execution of ExtractSVEvidenceSpark for a single input partition.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    find_breakpoint_evidence_spark::{
        buildMetadata, findGenomewideHighCoverageIntervalsToIgnore, EvidenceInput,
    },
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    structural_variation_discovery_arguments::FindBreakpointEvidenceSparkArgumentCollection,
    sv_read_classifier::ReadClassifier,
    sv_read_filter::SVReadFilter,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{
    fs::{self, File},
    io::{self, BufWriter, Write},
};

fn failure(e: io::Error) -> Failure {
    Failure(3, e.to_string())
}
pub(crate) fn validatePartition(ctx: &GATKSparkTool, args: &ParsedArguments) -> HtsResult<()> {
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
    let maximum = match (args.get("use-nio") == Some("true"), split) {
        (true, v) if v > 0 => v as u64,
        (true, _) => 128 << 20,
        (false, v) if v > 0 => (v as u64).min(32 << 20),
        _ => 32 << 20,
    };
    if length > maximum {
        return Err(Failure(
            69,
            "SV metadata requires one local input partition.".into(),
        ));
    }
    Ok(())
}

pub(crate) fn runTool(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    params: FindBreakpointEvidenceSparkArgumentCollection,
) -> HtsResult<()> {
    validatePartition(&ctx, args)?;
    let filter = SVReadFilter(params);
    let EvidenceInput {
        metadata,
        coverage,
        reads,
    } = buildMetadata(ctx, args, &filter)?;
    let ignore = findGenomewideHighCoverageIntervalsToIgnore(&metadata, coverage, &filter, args)?;
    let mut classifier = ReadClassifier::new(&metadata, &filter, &ignore);
    let output = HtsPath::new(args.get("output").ok_or("Missing output")?).map_err(user)?;
    let directory = output.toPath().map_err(user)?;
    if let Some(parent) = directory.parent() {
        fs::create_dir_all(parent).map_err(failure)?
    }
    if let Err(e) = fs::create_dir(directory) {
        if e.kind() == io::ErrorKind::AlreadyExists {
            let path = std::path::absolute(directory).map_err(failure)?;
            return Err(Failure(3,format!("org.apache.hadoop.mapred.FileAlreadyExistsException: Output directory file:{} already exists",path.display())));
        }
        return Err(failure(e));
    }
    let tmp = directory.join("_temporary");
    let mut save = || -> HtsResult<()> {
        let mut out = BufWriter::new(File::create_new(&tmp).map_err(failure)?);
        let records = crate::flat_map_gluer::applyMapFunc(
            |item| classifier.apply(item),
            reads.iter().map(Some),
            Some(None),
        );
        for evidence in records {
            writeln!(out, "{}", evidence?.stringRep()).map_err(failure)?;
        }
        out.flush().map_err(failure)?;
        fs::rename(&tmp, directory.join("part-00000")).map_err(failure)?;
        File::create_new(directory.join("_SUCCESS")).map_err(failure)?;
        Ok(())
    };
    let result = save();
    if result.is_err() {
        let _ = fs::remove_file(tmp);
    }
    result
}

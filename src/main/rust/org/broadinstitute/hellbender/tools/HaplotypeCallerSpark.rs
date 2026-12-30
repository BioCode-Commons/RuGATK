//! Local execution of HaplotypeCallerSpark's fast, ordered read shards.
//! Each shard owns a nonoverlapping call interval and a padded read query.
#![allow(non_snake_case)]
use crate::{
    assembly_region_walker_spark::AssemblyRegionWalkerSpark,
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    spark_command_line_program::SparkCommandLineProgram,
    variant_walker::native::user,
    variant_walker_base_native::enabled,
};
use ruhtsjdk::htsjdk::samtools::{SAMSequenceDictionary, SAMFileHeader, SortOrder};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub const DEFAULT_READSHARD_SIZE: i32 = 5000;
pub const NAME: &str = "HaplotypeCallerSpark";

pub(crate) fn extendArguments(fields: &mut Vec<Spec<'static>>) {
    for spec in fields.iter_mut() {
        if spec.name == "input" { spec.required = true; }
        if spec.name == "create-output-variant-index" { spec.short = "OVI"; }
    }
    fields.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    fields.extend([
        Spec::new(crate::spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME, "", false, false),
        Spec::new("bam-output", "bamout", false, false),
        Spec::new("strict", "", true, false),
        Spec::new("shuffle", "shuffle", true, false),
        Spec::new("read-shard-size", "read-shard-size", false, false),
        Spec::new("read-shard-padding", "read-shard-padding", false, false),
    ]);
}

pub(crate) fn validateOptions(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let output = args.get("output").ok_or("Missing output")?;
    if output.ends_with(".bcf") || output.ends_with(".bcf.gz") {
        return Err(user("It is currently not possible to write a BCF file on spark.  See https://github.com/broadinstitute/gatk/issues/4303 for more details ."));
    }
    let supplied = |key: &str| args.get(key).is_some_and(|s| s != "null");
    for (unsupported, message) in [
        (supplied("dbsnp"), "HaplotypeCallerSpark does not yet support -D or --dbsnp arguments"),
        (!args.values("comparison").is_empty(), "HaplotypeCallerSpark does not yet support -comp or --comp arguments"),
        (supplied("bam-output"), "HaplotypeCallerSpark does not yet support -bamout or --bamOutput"),
    ] {
        if unsupported { return Err(exception("java.lang.IllegalArgumentException", message)); }
    }
    for key in ["strict", "shuffle"] {
        if enabled(args, key, false) {
            return Err(Failure(69, format!("The local {NAME} backend does not implement --{key} true")));
        }
    }
    Ok(())
}

pub(crate) fn validateHeader(header: &SAMFileHeader) -> HtsResult<()> {
    if header.getSortOrder() != SortOrder::coordinate {
        return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",
                             "The reads must be coordinate sorted."));
    }
    Ok(())
}

pub(crate) fn plan(
    args: &ParsedArguments<'_>, intervals: &[SimpleInterval], dictionary: &SAMSequenceDictionary,
) -> HtsResult<AssemblyRegionWalkerSpark> {
    let parse = |key, default| args.get(key).map_or(Ok(default), |v| {
        crate::apply_bqsr_unique_arguments::integer(key, v)
    });
    let mut walker = AssemblyRegionWalkerSpark::default();
    walker.shardingArgs.readShardSize = parse("read-shard-size", DEFAULT_READSHARD_SIZE)?;
    walker.shardingArgs.readShardPadding = parse("read-shard-padding", walker.shardingArgs.readShardPadding)?;
    walker.editIntervals(Some(intervals), dictionary)?;
    Ok(walker)
}

pub(crate) fn runTool(
    args: &ParsedArguments<'_>, processAssemblyRegions: impl FnOnce() -> HtsResult<()>,
) -> HtsResult<()> {
    validateOptions(args)?;
    SparkCommandLineProgram::new(NAME, args).doWork(args, |_| {
        eprintln!("HaplotypeCallerSpark is for evaluation only. Results can differ from HaplotypeCaller.");
        processAssemblyRegions()
    })
}

pub(crate) fn run_cli_os(args: &[std::ffi::OsString]) -> std::process::ExitCode {
    crate::haplotype_caller_engine_native::run_spark_cli_os(args)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::SAMSequenceRecord;
    use rupicard_barclay::argparser::command_line_argument_parser::CommandLineArgumentParser;

    fn bind(extra: &[&str], check: impl FnOnce(&ParsedArguments<'_>)) {
        let mut fields = vec![Spec::new("output", "O", false, false),
                              Spec::new("dbsnp", "D", false, false),
                              Spec::new("comparison", "comp", false, true)];
        extendArguments(&mut fields);
        let raw: Vec<String> = extra.iter().map(|x| x.to_string()).collect();
        let parser = CommandLineArgumentParser::new(&fields);
        let args = parser.parseArgumentsWithPlugins(&raw, |_| Ok(())).unwrap();
        check(&args);
    }

    #[test]
    fn rejects_unsupported_inputs_before_starting_the_pipeline() {
        for (options, message) in [
            (vec!["-O","x.bcf.gz"], "BCF"),
            (vec!["-O","x.vcf","-D","db.vcf"], "--dbsnp"),
            (vec!["-O","x.vcf","-comp","comp.vcf"], "--comp"),
            (vec!["-O","x.vcf","-bamout","tmp.bam"], "--bamOutput"),
            (vec!["-O","x.vcf","--strict","true"], "--strict"),
            (vec!["-O","x.vcf","--shuffle","true"], "--shuffle"),
        ] {
            bind(&options, |args| {
                let failure = runTool(args, || panic!("must fail before traversing input")).unwrap_err();
                assert!(failure.1.contains(message));
            });
        }
    }

    #[test]
    fn split_intervals_tile_the_target_and_clip_context_at_contig_ends() {
        let dict = SAMSequenceDictionary::fromSequences(vec![SAMSequenceRecord::new("20", 112).unwrap()]).unwrap();
        let intervals = [SimpleInterval::new(Some("20"), 5, 110).unwrap()];
        bind(&["-O", "x.vcf", "--read-shard-size", "50", "--read-shard-padding", "10"], |args| {
            let plan = plan(args, &intervals, &dict).unwrap();
            let intervals = plan.intervalShards().iter().map(|shard| {
                let pad = shard.getPaddedSpan();
                (shard.getStart(), shard.getEnd(), pad.getStart(), pad.getEnd())
            }).collect::<Vec<_>>();
            assert_eq!(intervals, [(5,54,1,64), (55,104,45,112), (105,110,95,112)]);
        });
    }
}

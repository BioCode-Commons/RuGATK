//! Native CLI lifecycle for reference-wide ubiquitous-kmer discovery.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::runFileCommandWithSetup,
    failure::{Failure, HtsResult},
    find_bad_genomic_kmers_spark as core,
    flow_based_argument_collection_native::{integerArg, non_nullable},
    gatk_spark_tool::GATKSparkTool,
    main_program::ToolUsage,
    queryname_sam::scalarGATKPath,
    read_input_argument_collection::{bindReadValidationStringency, BoundReadPaths},
    spark_command_line_program::SparkCommandLineProgram,
};
use ruhtsjdk::htsjdk::{io::HtsPath, samtools::ValidationStringency};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

const TOOL: &str = "FindBadGenomicKmersSpark";
const DEFAULT_FILTERS: &[&str] = &["WellformedReadFilter"];

pub(crate) fn argumentSpecs() -> Vec<Spec<'static>> {
    let mut specs = vec![
        Spec::new("output", "O", false, false).required(),
        Spec::new("reference", "R", false, false)
            .required()
            .taggable(),
        Spec::new("k-size", "", false, false),
        Spec::new("kmer-max-dust-score", "", false, false),
        Spec::new("high-copy-fasta", "", false, false),
    ];
    for mut spec in crate::read_walker_native::ARGS.iter().copied() {
        if matches!(
            spec.name,
            "output"
                | "reference"
                | "verbosity"
                | "QUIET"
                | "tmp-dir"
                | "add-output-sam-program-record"
                | "add-output-vcf-command-line"
                | "disable-bam-index-caching"
        ) {
            continue;
        }
        if matches!(spec.name, "input" | "read-index") {
            spec.required = false;
            spec.taggable = true;
        }
        specs.push(spec);
    }
    specs.extend(
        crate::read_walker_native::library::ARGUMENTS
            .iter()
            .map(|(spec, _)| *spec),
    );
    specs.extend(crate::reads_spark_sink::ARGUMENTS);
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    specs.extend([
        Spec::new("program-name", "", false, false),
        Spec::new("bam-partition-size", "", false, false),
        Spec::new("use-nio", "", true, false),
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new(
            "add-output-vcf-command-line",
            "add-output-vcf-command-line",
            true,
            false,
        ),
    ]);
    specs
}

struct Options {
    reference: Option<HtsPath>,
    inputs: Vec<HtsPath>,
    policy: ValidationStringency,
    kSize: i32,
    maxDUSTScore: i32,
}
fn bind(args: &ParsedArguments<'_>) -> HtsResult<Options> {
    let reference = crate::reference_input_argument_collection::referenceSpecifier(
        scalarGATKPath(args, "reference"),
    )?;
    let inputs = BoundReadPaths::bindOptionalInputs(args)?;
    BoundReadPaths::bindIndices(args)?;
    let policy =
        bindReadValidationStringency(args)?.unwrap_or(ValidationStringency::DEFAULT_STRINGENCY);
    let kSize = integerArg(args, "k-size", 51)?;
    let maxDUSTScore = integerArg(args, "kmer-max-dust-score", 49)?;
    // These inherited fields are typed even though this tool does not create
    // a reads traversal, a reads sink, or use getRecommendedNumReducers().
    integerArg(args, "num-reducers", 0)?;
    for name in ["bam-partition-size", "splitting-index-granularity"] {
        if args.get(name) == Some("null") {
            return Err(non_nullable(name));
        }
    }
    crate::gatk_spark_tool::bamPartitionSplitSize(args)?;
    crate::reads_spark_sink::splittingIndexGranularity(args)?;
    crate::reads_spark_sink::validateShardOptions(args)?;
    crate::read_walker_native::sam::resolveReadFiltersWithStringency(
        args,
        DEFAULT_FILTERS,
        0,
        None,
        None,
        false,
    )?;
    Ok(Options {
        reference,
        inputs,
        policy,
        kSize,
        maxDUSTScore,
    })
}
fn doWork(args: &ParsedArguments<'_>, options: Options) -> HtsResult<()> {
    // Select the existing Rust inflater factory for the full input lifecycle,
    // including optional BAM headers, and restore the embedding configuration.
    let _inflater = rupicard_core::helpers::hts_records::native_inflater(
        args.get("use-jdk-inflater") == Some("true"),
    )
    .map_err(|error| Failure(3, error.to_string()))?;
    let program = SparkCommandLineProgram::new(TOOL, args);
    program.doWorkWithHeaderOnlyInputs(args, |context| {
        let inputs = GATKSparkTool::initializeReferenceInputs(
            context, args, options.reference.as_ref(), &options.inputs, options.policy,
        )?;
        let reference = inputs.reference.as_ref().ok_or_else(|| Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.engine.spark.datasources.ReferenceMultiSparkSource.getReferenceSequenceDictionary(htsjdk.samtools.SAMSequenceDictionary)\" because \"ref\" is null".into()))?;
        let readsDictionary = inputs.reads.as_ref().map(|reads| reads.getHeader().getSequenceDictionary());
        let mut kmers = core::findBadGenomicKmersWithSerializer(
            options.kSize, options.maxDUSTScore, reference, readsDictionary, context.javaSerializer,
        )?;
        if let Some(highCopy) = args.get("high-copy-fasta").filter(|value| *value != "null") {
            let additional = core::processFasta(options.kSize, options.maxDUSTScore, highCopy)?;
            kmers = crate::sv_annotation_utils::uniquify(&kmers, &additional)?;
        }
        let output = args.get("output").filter(|value| *value != "null")
            .ok_or_else(|| Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into()))?;
        crate::sv_file_utils::writeKmersFile(output, options.kSize, kmers)
    })
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    runFileCommandWithSetup(
        args,
        &argumentSpecs(),
        ToolUsage::FindBadGenomicKmersSpark,
        Some((TOOL, crate::tool_status::ToolStatus::Beta)),
        bind,
        doWork,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_barclay::argparser::command_line_argument_parser::CommandLineArgumentParser;

    #[test]
    fn reference_only_defaults_and_optional_input_clears() {
        let specs = argumentSpecs();
        let parser = CommandLineArgumentParser::new(&specs);
        let tokens = [
            "-R",
            "reference.fa",
            "-O",
            "output.txt",
            "--k-size",
            "7",
            "-I",
            "reads.bam",
            "-I",
            "null",
        ]
        .map(str::to_owned);
        let args = parser.parseArguments(&tokens).unwrap();
        let options = bind(&args).unwrap();
        assert!(options.inputs.is_empty());
        assert_eq!(options.kSize, 7);
        assert_eq!(options.maxDUSTScore, 49);
        let tokens = ["-R", "reference.fa", "-O", "output.txt"].map(str::to_owned);
        let args = parser.parseArguments(&tokens).unwrap();
        let options = bind(&args).unwrap();
        assert_eq!(options.kSize, 51);
        assert_eq!(options.maxDUSTScore, 49);
    }

    #[test]
    fn primitive_nulls_fail_during_binding() {
        let specs = argumentSpecs();
        let parser = CommandLineArgumentParser::new(&specs);
        for name in ["k-size", "kmer-max-dust-score"] {
            let tokens = vec![
                "-R".into(),
                "reference.fa".into(),
                "-O".into(),
                "output.txt".into(),
                format!("--{name}"),
                "null".into(),
            ];
            let args = parser.parseArguments(&tokens).unwrap();
            let error = bind(&args).err().unwrap();
            assert_eq!(error.0, 1);
            assert_eq!(
                error.1,
                format!(
                    "Illegal argument value: Argument '{name}' is not a nullable argument type."
                )
            );
        }
    }
}

//! Hidden command routes and indexed feature inputs for the walker examples.
use crate::{
    failure::HtsResult,
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_tool_native::{load_master_for_reads, sequences, InputHeaders},
    locus_walker_contexts::LocusWalker,
    locus_walker_native::MAX_DEPTH_PER_SAMPLE_NAME,
    read_walker_native::sam::{sam_specs, ReadToolOptions},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{samtools::SAMSequenceDictionary, variant::vcf::VCFReader};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsString, process::ExitCode};
#[path = "ExampleLocusWalker.rs"]
mod locus;
#[path = "ExampleReferenceWalker.rs"]
mod reference;
use locus::ExampleLocusWalker;
#[path = "ExampleAssemblyRegionWalker.rs"]
mod assembly;
#[path = "ExampleAssemblyRegionWalkerSpark.rs"]
mod assembly_spark;

pub(crate) fn run_os(name: &str, args: &[OsString]) -> Option<ExitCode> {
    if matches!(
        name,
        "ExampleIntervalWalkerSpark" | "ExampleLocusWalkerSpark" | "ExampleAssemblyRegionWalkerSpark"
    ) {
        return Some(run_spark(name, args));
    }
    if name == "ExampleAssemblyRegionWalker" {
        let mut specs = sam_specs(true, ReadToolOptions::ARGUMENTS);
        assembly::specs(&mut specs, false);
        return Some(crate::queryname_sam::run_cli(args, &specs, |a| {
            if crate::main_program::handle_file_request(name, a)? {
                return Ok(());
            }
            ReadToolOptions::validate_shard_limit(a)?;
            ReadToolOptions::parse_numeric(a)?;
            assembly::run(a)
        }));
    }
    let by_reference = match name {
        "ExampleReferenceWalker" => true,
        "ExampleLocusWalker" => false,
        _ => return None,
    };
    let mut specs = sam_specs(by_reference, ReadToolOptions::ARGUMENTS);
    if by_reference {
        specs.retain(|s| s.name != "output");
        for spec in &mut specs {
            if spec.name == "input" {
                spec.required = false;
            }
        }
        specs.push(
            Spec::new("variant", "V", false, false)
                .taggable()
                .required(),
        );
    } else {
        for spec in &mut specs {
            if spec.name == "output" {
                spec.required = ExampleLocusWalker::REQUIRES_OUTPUT;
            }
        }
        specs.extend_from_slice(ExampleLocusWalker::ARGUMENTS);
        specs.push(Spec::new(
            MAX_DEPTH_PER_SAMPLE_NAME,
            MAX_DEPTH_PER_SAMPLE_NAME,
            false,
            false,
        ));
    }
    Some(crate::queryname_sam::run_cli(args, &specs, |parsed| {
        if crate::main_program::handle_file_request(name, parsed)? {
            return Ok(());
        }
        ReadToolOptions::validate_shard_limit(parsed)?;
        ReadToolOptions::parse_numeric(parsed)?;
        if by_reference {
            reference::run(parsed)
        } else {
            ExampleLocusWalker::traverse(parsed)
        }
    }))
}
fn tracks(
    args: &ParsedArguments,
    reference: Option<&SAMSequenceDictionary>,
    reads: Option<&SAMSequenceDictionary>,
    cram: bool,
) -> HtsResult<Vec<FeatureDataSource>> {
    let master = load_master_for_reads(args)?;
    let sources = open_tracks(args)?;
    if args.get("disable-sequence-dictionary-validation") != Some("true") {
        let headers = if let Some(dict) = reads {
            InputHeaders::reads_and_features(
                master.as_ref().map(sequences).transpose()?,
                reference.map(sequences).transpose()?,
                dict,
                cram,
            )?
        } else {
            InputHeaders::forVariantWalker(master.as_ref(), reference)?
        };
        let mut dictionaries = Vec::new();
        for track in &sources {
            if let Some(dict) = track.getSequenceDictionary()? {
                dictionaries.push(sequences(&dict)?);
            }
        }
        headers.validate_sequence_dictionaries(
            None,
            &dictionaries.iter().map(Vec::as_slice).collect::<Vec<_>>(),
        )?;
    }
    Ok(sources)
}
fn close_tracks(tracks: &mut [FeatureDataSource]) -> HtsResult<()> {
    let mut result = Ok(());
    for track in tracks {
        track.printCacheStats();
        result = result.and(track.reader.close().map_err(user));
    }
    result
}

fn open_tracks(args: &ParsedArguments) -> HtsResult<Vec<FeatureDataSource>> {
    if let Some(path) = crate::queryname_sam::scalarGATKPath(args, "knownVariants") {
        let tag = args.tags("knownVariants").first().and_then(Option::as_deref);
        return Ok(vec![FeatureDataSource::new(path, tag)?]);
    }
    let sources = args
        .values("variant")
        .iter()
        .enumerate()
        .map(|(i, path)| {
            FeatureDataSource::new(path, args.tags("variant").get(i).and_then(Option::as_deref))
        })
        .collect::<HtsResult<Vec<_>>>()?;
    Ok(sources)
}
#[path = "ExampleIntervalWalkerSpark.rs"]
mod interval_spark;
#[path = "ExampleLocusWalkerSpark.rs"]
mod locus_spark;
fn run_spark(name: &str, args: &[OsString]) -> ExitCode {
    use crate::{
        gatk_spark_tool::GATKSparkTool, spark_command_line_program::SparkCommandLineProgram,
    };
    let intervals = name == "ExampleIntervalWalkerSpark";
    let assembly = name == "ExampleAssemblyRegionWalkerSpark";
    let mut specs = spark_specs(intervals);
    if assembly {
        assembly::specs(&mut specs, true);
    } else {
        specs.extend_from_slice(ExampleLocusWalker::ARGUMENTS);
    }
    specs.push(Spec::new("shuffle", "shuffle", true, false));
    if !intervals && !assembly {
        specs.push(Spec::new(
            MAX_DEPTH_PER_SAMPLE_NAME,
            MAX_DEPTH_PER_SAMPLE_NAME,
            false,
            false,
        ));
        specs.push(Spec::new(
            "read-shard-size",
            "read-shard-size",
            false,
            false,
        ));
    }
    crate::main_program::run_spark_example(name, args, &specs, |a| {
        if matches!(a.get("output"), None | Some("null")) {
            return Err(crate::failure::Failure(
                3,
                "java.lang.IllegalArgumentException: Output path is null".into(),
            ));
        }
        SparkCommandLineProgram::new(name, a).doWorkWithProperties(
            a,
            crate::reads_spark_sink::takeUMask,
            |context, mask| {
                let permissions =
                    crate::non_checksum_local_file_system::OutputPermissions::getUMask(mask)
                        .map_err(|e| crate::failure::Failure(3, e))?;
                let defaults = if assembly { assembly::FILTERS } else { &["WellformedReadFilter"] };
                let ctx = GATKSparkTool::initializeInputs(context, a, defaults)?;
                let mut variants = open_tracks(a)?;
                let result = if assembly {
                    assembly_spark::run(ctx, a, &mut variants, permissions)
                } else if intervals {
                    interval_spark::run(ctx, a, &mut variants, permissions)
                } else {
                    locus_spark::run(ctx, a, &mut variants, permissions)
                };
                result.and(close_tracks(&mut variants))
            },
        )
    })
}

pub(crate) fn spark_specs(intervals: bool) -> Vec<Spec<'static>> {
    use crate::{
        read_walker_native::{library, ARGS},
        spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME,
    };
    let mut specs = ARGS.to_vec();
    specs.retain(|s| {
        !matches!(
            s.name,
            "disable-bam-index-caching" | "add-output-sam-program-record"
        )
    });
    for s in &mut specs {
        match s.name {
            "intervals" => s.required = intervals,
            "input" => s.required = !intervals,
            _ => {}
        }
        if matches!(s.name, "input" | "reference" | "read-index" | "tmp-dir") {
            s.taggable = true;
        }
    }
    specs.extend(library::ARGUMENTS.iter().map(|(s, _)| *s));
    specs.extend(crate::reads_spark_sink::ARGUMENTS);
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);

    specs.extend([
        Spec::new(SPARK_PROGRAM_NAME_LONG_NAME, "", false, false),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("bam-partition-size", "", false, false),
        Spec::new("use-nio", "", true, false),
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new("gatk-config-file", "", false, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
    ]);
    specs
}

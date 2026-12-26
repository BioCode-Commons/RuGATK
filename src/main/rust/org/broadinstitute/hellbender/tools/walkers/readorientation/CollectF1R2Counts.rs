//! CollectF1R2Counts.java. Shared Mutect2 filters and LocusWalker traversal.
#![allow(non_snake_case)]
use crate::{
    collect_f1r2_counts_argument_collection::CollectF1R2CountsArgumentCollection,
    copy_number_argument_validation_utils::integer,
    f1r2_counts_collector_native::F1R2CountsCollector,
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    locus_walker_native::{traverseCoveredLoci, MAX_DEPTH_PER_SAMPLE_NAME},
    mutect2_engine::{
        makeStandardMutect2ReadFilters, MIN_READ_LENGTH, READ_QUALITY_FILTER_THRESHOLD,
    },
    read_walker_native::{library, sam::withReadLengthDefault, ReadsPathDataSource, ARGS},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::collectionWithFiles,
    sequence_dictionary_utils::validateDictionaries,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::QueryInterval,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};

fn run(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let options = CollectF1R2CountsArgumentCollection::new(args)?;
    let maxDepth = integer(args, MAX_DEPTH_PER_SAMPLE_NAME, 0)?;
    if maxDepth > 0 {
        return Err(Failure(
            69,
            "LocusWalker downsampling is not available.".into(),
        ));
    }
    let mut filters = withReadLengthDefault(
        args,
        makeStandardMutect2ReadFilters(),
        READ_QUALITY_FILTER_THRESHOLD,
        Some(MIN_READ_LENGTH),
    )?;
    for name in args.values("disable-read-filter") {
        if matches!(
            name.as_str(),
            "ReadLengthReadFilter" | "MappingQualityReadFilter"
        ) {
            crate::read_walker_native::filter_options::native::warning(&format!(
                "Values were supplied for ({name}) that is also disabled"
            ));
        }
    }
    let reference = HtsPath::new(args.get("reference").unwrap()).map_err(user)?;
    let refPath = reference.toPath().map_err(user)?;
    let mut reference = ReferenceContext::new(refPath)?;
    let mut source = ReadsPathDataSource::new(args, Some(refPath))?;
    let header = source.getHeader();
    let dict = header.getSequenceDictionary();
    let master = reference.getSequenceDictionary()?;
    let specs = args
        .values("intervals")
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    let collection = collectionWithFiles(&specs, args, master)?;
    let (intervals, unmapped) = collection.getReadTraversalParameters(master)?;
    if args.get("disable-sequence-dictionary-validation") != Some("true") {
        validateDictionaries(
            "reference",
            &sequences(master)?,
            "reads",
            &sequences(dict)?,
            source.has_cram,
        )?;
    }
    let mut regions = Vec::new();
    if collection.intervalsSpecified() {
        for v in &intervals {
            regions.push(
                QueryInterval::new(
                    dict.getSequenceIndex(v.getContig()),
                    v.getStart(),
                    v.getEnd(),
                )
                .map_err(user)?,
            );
        }
    }
    let regions = QueryInterval::optimizeIntervals(&mut regions);
    source.setTraversalBounds(&regions, unmapped)?;
    let mut collector = F1R2CountsCollector::new(options, header, &mut reference)?;
    let status = if maxDepth < 0 {
        Err(Failure(1,format!("Argument max-depth-per-sample has a bad value: {maxDepth}. should be a positive number")))
    } else {
        traverseCoveredLoci(
            &mut collector,
            &mut source,
            &intervals,
            &regions,
            unmapped,
            &mut filters,
        )
    };
    let close =
        collector.closeAndArchiveFiles(Path::new(args.get("output").unwrap()), status.is_ok());
    reference.close()?;
    status.and(close)?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

fn instanceMain(argv: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let values = argv
        .iter()
        .map(|s| {
            s.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut specs = vec![
        Spec::new("output", "O", false, false).required(),
        Spec::new("reference", "R", false, false).required(),
        Spec::new(MAX_DEPTH_PER_SAMPLE_NAME, "", false, false),
    ];
    specs.extend(CollectF1R2CountsArgumentCollection::OPTIONS);
    specs.extend(
        ARGS.iter()
            .filter(|s| !matches!(s.name, "output" | "reference"))
            .copied(),
    );
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    let args = CommandLineArgumentParser::new(&specs)
        .parseArguments(&values)
        .map_err(|e| Failure(1, e.message))?;
    run(&args)
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}

//! Compare the ordered, merged intervals from two independent arguments.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::runFileCommandWithSetup,
    failure::{Failure, HtsResult},
    genome_loc::GenomeLoc,
    interval_utils::equateIntervals,
    main_program::ToolUsage,
    queryname_sam::{exception, scalarGATKPath},
    reference_context_native::ReferenceContext,
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    required_interval_argument_collection::collectionWithFiles,
    required_reference_input_argument_collection::{RequiredReferenceInputArgumentCollection, REFERENCE},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("L", "", false, false).required().suppress_file_expansion(),
    Spec::new("L2", "", false, false).required().suppress_file_expansion(),
    REFERENCE.taggable(),
];

fn getGenomeLocs(
    args: &ParsedArguments<'_>,
    dictionary: &SAMSequenceDictionary,
    spec: &str,
) -> HtsResult<Vec<GenomeLoc>> {
    // CompareIntervalLists always merges adjacent as well as overlapping
    // intervals. Use the same input decoders and ALL rule on each side.
    let (intervals, unmapped) = collectionWithFiles(&[spec], args, dictionary)?
        .getReadTraversalParameters(dictionary)?;
    let mut locations = Vec::with_capacity(intervals.len() + usize::from(unmapped));
    for interval in intervals {
        let contig = interval.getContig();
        let sequence = dictionary.getSequence(contig)
            .ok_or_else(|| user(format!("Unknown contig {contig}")))?;
        locations.push(GenomeLoc {
            index: sequence.getSequenceIndex(),
            start: interval.getStart(),
            stop: interval.getEnd(),
            length: sequence.getSequenceLength(),
        });
    }
    if unmapped {
        locations.push(GenomeLoc::UNMAPPED);
    }
    Ok(locations)
}

fn bind(args: &ParsedArguments<'_>) -> HtsResult<Option<RequiredReferenceInputArgumentCollection>> {
    // Required presence is checked separately. A cleared reference reaches
    // ReferenceFileSource only after successful command startup.
    scalarGATKPath(args, "reference")
        .map(|raw| RequiredReferenceInputArgumentCollection::new(Some(raw)))
        .transpose()
}

fn doWork(
    args: &ParsedArguments<'_>,
    input: Option<RequiredReferenceInputArgumentCollection>,
) -> HtsResult<()> {
    let input = input.ok_or_else(|| exception(
        "java.lang.IllegalArgumentException", "Null object is not allowed here.",
    ))?;
    let path = input.getReferencePath()?.expect("required reference");
    let reference = ReferenceContext::new(path)?;
    let dictionary = reference.getSequenceDictionary()?.clone();
    reference.close()?;

    // IntervalUtils.parseIntervalArguments checks each string at first use.
    let intervals = |key: &str| {
        let raw = args.get(key).filter(|&v| v != "null")
            .ok_or_else(|| exception("java.lang.IllegalArgumentException", "arg is null"))?;
        getGenomeLocs(args, &dictionary, raw)
    };
    let first = intervals("L")?;
    let second = intervals("L2")?;
    let difference = equateIntervals(first, second, |loc| {
        if loc == GenomeLoc::UNMAPPED {
            return Ok("unmapped".to_owned());
        }
        let contig = dictionary.getSequenceByIndex(loc.index)
            .and_then(|sequence| sequence.getSequenceName())
            .ok_or_else(|| Failure(3, "Missing dictionary contig".into()))?;
        Ok(loc.toString(contig))
    }).map_err(|failure| {
        if failure.1 == "java.util.NoSuchElementException" {
            Failure(3, format!("{}\nRust source: IntervalUtils.equateIntervals", failure.1))
        } else {
            failure
        }
    })?;
    if let Some(message) = difference {
        return Err(user(format!("Intervals are not equal: \n{message}")));
    }
    println!("Intervals are equal\nTool returned:\n0");
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    runFileCommandWithSetup(
        args, OPTIONS, ToolUsage::CompareIntervalLists, None,
        bind, doWork,
    )
}

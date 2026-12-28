//! Compare the ordered, merged intervals from two independent arguments.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::withVerbosity,
    failure::{Failure, HtsResult},
    genome_loc::GenomeLoc,
    interval_utils::equateIntervals,
    main_program::ToolUsage,
    queryname_sam::{run_cli_with_usage, scalarGATKPath},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::collectionWithFiles,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("L", "", false, false).required().suppress_file_expansion(),
    Spec::new("L2", "", false, false).required().suppress_file_expansion(),
    Spec::new("reference", "R", false, false).required().taggable(),
    Spec::new("tmp-dir", "", false, false).taggable(),
    Spec::new("gatk-config-file", "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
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

fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let reference = scalarGATKPath(args, "reference").ok_or_else(|| {
        ToolUsage::CompareIntervalLists.print_parse_error_usage();
        Failure(1, "Argument reference was missing: Argument 'reference' is required".into())
    })?;
    let path = HtsPath::new(reference).map_err(user)?;
    let reference = ReferenceContext::new(path.toPath().map_err(user)?)?;
    let dictionary = reference.getSequenceDictionary()?.clone();
    reference.close()?;

    let first = getGenomeLocs(args, &dictionary, args.get("L").expect("required L"))?;
    let second = getGenomeLocs(args, &dictionary, args.get("L2").expect("required L2"))?;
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
    run_cli_with_usage(
        args, OPTIONS, crate::gkl_bgzf::Level::Writer, Some(ToolUsage::CompareIntervalLists),
        |_| Ok(()),
        |parsed, _, ()| withVerbosity(parsed.get("verbosity"), || doWork(parsed)),
    )
}

//! Prepare padded, nonoverlapping reference bins for coverage collection.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::{
        illegalArgument, integer, validateIntervalArgumentCollection, validateOutputFiles,
    },
    failure::{Failure, HtsResult},
    nucleotide::Nucleotide,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    simple_interval::SimpleInterval,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::{Interval, IntervalList},
        SAMSequenceDictionary,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};

pub const BIN_LENGTH_LONG_NAME: &str = "bin-length";
pub const PADDING_LONG_NAME: &str = "padding";

const FIELDS: &[Spec<'static>] = &[
    Spec::new(BIN_LENGTH_LONG_NAME, "", false, false),
    Spec::new(PADDING_LONG_NAME, "", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

fn nonnegative(args: &ParsedArguments, name: &str, default: i32) -> HtsResult<i32> {
    let value = integer(args, name, default)?;
    if value < 0 {
        return Err(Failure(
            1,
            format!("Argument {name} has a bad value: {value}. minimum allowed value 0"),
        ));
    }
    Ok(value)
}

fn validateArguments(args: &ParsedArguments, output: &Path) -> HtsResult<()> {
    if args.has("intervals") || args.has("exclude-intervals") {
        validateIntervalArgumentCollection(
            args.get("interval-set-rule").unwrap_or("UNION"),
            integer(args, "interval-exclusion-padding", 0)?,
            integer(args, "interval-padding", 0)?,
            args.get("interval-merging-rule").unwrap_or("ALL"),
        )?;
    }
    validateOutputFiles(&[output])
}

fn padIntervals(
    inputIntervals: &[SimpleInterval],
    padding: i32,
    sequenceDictionary: &SAMSequenceDictionary,
) -> HtsResult<IntervalList> {
    let mut paddedIntervals = Vec::with_capacity(inputIntervals.len());
    for interval in inputIntervals {
        let name = interval.getContig();
        let length = sequenceDictionary
            .getSequence(name)
            .ok_or_else(|| illegalArgument(format!("Unknown contig {name}")))?
            .getSequenceLength();
        let start = 1.max(interval.getStart().wrapping_sub(padding));
        let end = length.min(interval.getEnd().wrapping_add(padding));
        paddedIntervals.push(SimpleInterval::new(Some(name), start, end).map_err(illegalArgument)?);
    }
    // Split an overlap at the midpoint of the ORIGINAL endpoints. The next
    // pair sees the newly adjusted start, as in the Java in-place loop.
    for i in 0..paddedIntervals.len().saturating_sub(1) {
        let (left, right) = paddedIntervals.split_at_mut(i + 1);
        let this = &mut left[i];
        let next = &mut right[0];
        if this.overlaps(Some(next)) {
            let originalThisEnd = inputIntervals[i].getEnd();
            let originalNextStart = inputIntervals[i + 1].getStart();
            let newThisEnd = originalThisEnd.wrapping_add(originalNextStart) / 2;
            let newNextStart = newThisEnd.wrapping_add(1);
            *this = SimpleInterval::new(Some(this.getContig()), this.getStart(), newThisEnd)
                .map_err(illegalArgument)?;
            *next = SimpleInterval::new(Some(next.getContig()), newNextStart, next.getEnd())
                .map_err(illegalArgument)?;
        }
    }
    let mut paddedIntervalList = IntervalList::withDictionary(sequenceDictionary.clone());
    for interval in paddedIntervals {
        paddedIntervalList
            .add(Interval::new(
                interval.getContig(),
                interval.getStart(),
                interval.getEnd(),
            ))
            .map_err(illegalArgument)?;
    }
    Ok(paddedIntervalList)
}

fn generateBins(
    preparedIntervalList: &IntervalList,
    binLength: i32,
    sequenceDictionary: &SAMSequenceDictionary,
) -> HtsResult<IntervalList> {
    if binLength == 0 {
        return IntervalList::copyOf(preparedIntervalList).map_err(illegalArgument);
    }
    let mut bins = IntervalList::withDictionary(sequenceDictionary.clone());
    for interval in preparedIntervalList.getIntervals() {
        let mut binStart = interval.getStart();
        while binStart <= interval.getEnd() {
            let binEnd = binStart
                .saturating_add(binLength - 1)
                .min(interval.getEnd());
            bins.add(Interval::new(interval.getContig(), binStart, binEnd))
                .map_err(illegalArgument)?;
            if binEnd == interval.getEnd() {
                break;
            }
            binStart = binEnd + 1;
        }
    }
    Ok(bins)
}

fn filterBinsContainingOnlyNs(
    unfilteredBins: &IntervalList,
    reference: &mut ReferenceContext,
) -> HtsResult<IntervalList> {
    let mut bins = IntervalList::withDictionary(reference.getSequenceDictionary()?.clone());
    for interval in unfilteredBins.getIntervals() {
        let name = interval
            .getContig()
            .ok_or_else(|| illegalArgument("Missing interval contig"))?;
        let mut start = i64::from(interval.getStart());
        let end = i64::from(interval.getEnd());
        while start <= end {
            let bases = reference.sequentialBases(name, start, end)?;
            if bases
                .iter()
                .any(|&b| Nucleotide::decode(b) != Nucleotide::N)
            {
                bins.add(interval.clone()).map_err(illegalArgument)?;
                break;
            }
            start += bases.len() as i64;
        }
    }
    Ok(bins)
}

fn onTraversalSuccess(
    mut reference: ReferenceContext,
    intervals: Vec<SimpleInterval>,
    binLength: i32,
    padding: i32,
    output: &Path,
) -> HtsResult<()> {
    let dict = reference.getSequenceDictionary()?;
    let padded = padIntervals(&intervals, padding, dict)?;
    let unfiltered = generateBins(&padded, binLength, dict)?;
    let bins = filterBinsContainingOnlyNs(&unfiltered, &mut reference)?;
    reference.close()?;
    bins.write(output)
        .map_err(|e| Failure(3, format!("htsjdk.samtools.SAMException: {e}")))
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let args = CommandLineArgumentParser::new(FIELDS)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    let binLength = nonnegative(&args, BIN_LENGTH_LONG_NAME, 1000)?;
    let padding = nonnegative(&args, PADDING_LONG_NAME, 250)?;
    let output = Path::new(
        args.get("output")
            .ok_or("Argument output was missing: Argument 'output' is required")?,
    );
    let path = HtsPath::new(
        args.get("reference")
            .ok_or("Argument reference was missing: Argument 'reference' is required")?,
    )
    .map_err(user)?;
    let reference = ReferenceContext::new(path.toPath().map_err(user)?)?;
    let specs = args
        .values("intervals")
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    let intervals = resolveIntervals(&specs, &args, reference.getSequenceDictionary()?)?;
    validateArguments(&args, output)?;
    onTraversalSuccess(reference, intervals, binLength, padding, output)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}

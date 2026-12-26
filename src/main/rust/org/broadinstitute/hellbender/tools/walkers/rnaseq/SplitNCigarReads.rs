//! SplitNCigarReads.java. Preserve the input order of each split family and
//! use the mate corrections from the first traversal on the second pass.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::{clipCigar, countRefBasesAndClips, CigarElement},
    clipping_op_native::{converted, elements},
    copy_number_argument_validation_utils::integer,
    failure::HtsResult,
    mapping_quality_read_transformer::MappingQualityReadTransformer,
    multiple_pass_read_walker::forEachRead,
    ndn_cigar_read_transformer,
    overhang_fixing_manager::{Options, OverhangFixingManager},
    queryname_sam::{createSAMWriter, exception, sam_error},
    read_clipper_native::ReadClipper,
    read_walker_native::sam::run_sam,
    reference_context_native::ReferenceContext,
    sa_tag_builder::SATagBuilder,
};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarOperator, SAMFileHeader, SAMRecord, SAMTagValue};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsString, process::ExitCode};

const ARGS: &[Spec<'static>] = &[
    Spec::new("refactor-cigar-string", "fixNDN", true, false),
    Spec::new("skip-mapping-quality-transform", "skip-mq-transform", true, false),
    Spec::new("max-reads-in-memory", "", false, false),
    Spec::new("max-mismatches-in-overhang", "", false, false),
    Spec::new("max-bases-in-overhang", "", false, false),
    Spec::new("do-not-fix-overhangs", "", true, false),
    Spec::new("process-secondary-alignments", "", true, false),
];

fn onTraversalStart(
    header: &SAMFileHeader, args: &ParsedArguments<'_>, options: Options,
) -> HtsResult<OverhangFixingManager> {
    let mut header = header.tryClone().map_err(|e| exception(e.className(), e))?;
    // The walker requests a header before opening the reference. Creating
    // the SAM writer asks for that header again, adding the next unique PG.
    crate::queryname_sam::getHeaderForSAMWriter("SplitNCigarReads", &mut header, args)?;
    let reference = ReferenceContext::new(args.get("reference").expect("required reference"))?;
    let writer = createSAMWriter("SplitNCigarReads", false, header, args)?;
    Ok(OverhangFixingManager::new(options, writer, reference))
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let options = Options {
        maxRecordsInMemory: integer(args, "max-reads-in-memory", 150000)?,
        maxMismatchesInOverhang: integer(args, "max-mismatches-in-overhang", 1)?,
        maxBasesInOverhang: integer(args, "max-bases-in-overhang", 40)?,
        doNotFixOverhangs: args.get("do-not-fix-overhangs") == Some("true"),
        processSecondaryReads: args.get("process-secondary-alignments") == Some("true"),
    };
    let refactor = args.get("refactor-cigar-string") == Some("true");
    let skip = args.get("skip-mapping-quality-transform") == Some("true");
    let quality = MappingQualityReadTransformer { fromQuality: 255, toQuality: 60 };
    let mut state = None;
    let status: HtsResult<()> = (|| {
        for pass in 0..2 {
            forEachRead(
                args, &["AllowAllReadsReadFilter"], &mut state,
                |header| onTraversalStart(header, args, options),
                |read| if refactor { ndn_cigar_read_transformer::apply(read) } else { Ok(()) },
                |manager, mut read| {
                    if !skip { quality.apply(&mut read); }
                    splitNCigarRead(read, manager, options.processSecondaryReads)
                },
            )?;
            if pass == 0 {
                state.as_mut().expect("traversal initialized").activateWriting()?;
            }
        }
        Ok(())
    })();
    let closed = state.map(OverhangFixingManager::closeTool).transpose();
    status.and(closed.map(|_| ()))
}

fn hasMatch(section: &[CigarElement]) -> bool {
    section.iter().any(|e| matches!(e.operator, b'M' | b'=' | b'X' | b'I' | b'D'))
}

fn trimmed(
    cigar: &Cigar, e: &[CigarElement], start: usize, end: usize,
) -> HtsResult<(usize, usize)> {
    let mut first = start;
    let mut second = end;
    while first < end && e[first].operator == b'D' { first += 1; }
    while second > start && e[second-1].operator == b'D' { second -= 1; }
    if first > second {
        return Err(exception("java.lang.IllegalArgumentException", format!(
            "Cannot split this read (might be an empty section between Ns, for example 1N1D1N): {cigar}"
        )));
    }
    Ok((first, second))
}

// For the MC attribute only the CIGAR of the first surviving section is
// used. No sequence, qualities or reference lookup belong to the mate.
fn mateCigar(text: &str) -> HtsResult<String> {
    let cigar = Cigar::fromCigarString(text)
        .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
    if !cigar.getCigarElements().iter().any(|e| e.getOperator() == CigarOperator::N) {
        return Ok(cigar.to_string());
    }
    let e = elements(&cigar);
    let mut start = 0;
    let mut first = None;
    for end in 0..=e.len() {
        if end != e.len() && e[end].operator != b'N' { continue; }
        if hasMatch(&e[start..end]) && (first.is_some() || end < e.len()) {
            let (from, to) = trimmed(&cigar, &e, start, end)?;
            first.get_or_insert((from, to));
        }
        start = end + 1;
    }
    let Some((from, to)) = first else { return Ok(cigar.to_string()); };
    let offset = |end: usize| e[..end].iter().filter(|op| op.consumes_read_bases)
        .fold(0i32, |sum, op| sum.wrapping_add(op.length));
    let length = offset(e.len());
    if length <= 2 { return Ok(cigar.to_string()); }
    let mut clipped = if offset(to) < length {
        converted(clipCigar(&e, offset(to), length, b'S'))?
    } else { cigar };
    if offset(from) > 0 {
        clipped = converted(clipCigar(&elements(&clipped), 0, offset(from), b'S'))?;
    }
    Ok(clipped.to_string())
}

fn splitNCigarRead(
    mut read: SAMRecord, manager: &mut OverhangFixingManager, secondary: bool,
) -> HtsResult<()> {
    if let Some(mc) = read.getStringAttribute("MC").map_err(|e| exception(e.className(), e))? {
        // A canonical single match is already the final MC. The bound
        // keeps the integer parser and its overflow checks on long inputs.
        let unchanged = mc.strip_suffix('M').is_some_and(|s| {
            (1..=8).contains(&s.len()) && !s.starts_with('0') && s.bytes().all(|b| b.is_ascii_digit())
        });
        if !unchanged {
            let new = mateCigar(mc)?;
            read.setAttribute("MC", SAMTagValue::String(new)).map_err(|e| exception(e.className(), e))?;
        }
    }
    manager.setPredictedMateInformation(&mut read)?;
    let cigar = read.getCigar().map_err(sam_error)?;
    if (!secondary && read.getFlags() & 0x100 != 0)
        || !cigar.getCigarElements().iter().any(|e| e.getOperator() == CigarOperator::N)
    {
        return manager.addReadGroup(vec![read]);
    }
    let e = elements(cigar);
    let mut family = Vec::with_capacity(2);
    let mut start = 0;
    for (end, op) in e.iter().enumerate() {
        if op.operator != b'N' { continue; }
        if hasMatch(&e[start..end]) {
            let copy = read.deepCopy().map_err(sam_error)?;
            family.push(splitReadBasedOnCigar(copy, &e, start, end, Some(manager))?);
        }
        start = end + 1;
    }
    if family.is_empty() {
        family.push(read);
    } else if hasMatch(&e[start..]) {
        // The last section can take ownership of the source record.
        family.push(splitReadBasedOnCigar(read, &e, start, e.len(), None)?);
    }
    manager.addReadGroup(family)
}

fn splitReadBasedOnCigar(
    mut read: SAMRecord, e: &[CigarElement], start: usize, end: usize,
    manager: Option<&mut OverhangFixingManager>,
) -> HtsResult<SAMRecord> {
    let (first, second) = trimmed(read.getCigar().map_err(sam_error)?, e, start, end)?;
    let count = |a: usize, b: usize| countRefBasesAndClips(e, a as i32, b as i32)
        .map_err(|err| exception("java.lang.IllegalArgumentException", err));
    let startRefIndex = read.getUnclippedStart().map_err(sam_error)?
        .wrapping_add(count(0, first)?);
    let stopRefIndex = startRefIndex.wrapping_add(count(first, second)?).wrapping_sub(1);
    if let Some(manager) = manager {
        let splitStart = startRefIndex.wrapping_add(count(first, end)?);
        let splitEnd = splitStart.wrapping_add(e[end].length).wrapping_sub(1);
        manager.addSplicePosition(read.getReferenceName(), splitStart, splitEnd)?;
    }
    ReadClipper::softClipToRegionIncludingClippedBases(&mut read, startRefIndex, stopRefIndex)?;
    Ok(read)
}

pub(crate) fn repairSupplementaryTags(reads: &mut [SAMRecord]) -> HtsResult<()> {
    for read in &mut *reads {
        for tag in ["NM", "MD", "NH"] {
            read.setAttribute(tag, None::<SAMTagValue>).map_err(|e| exception(e.className(), e))?;
        }
    }
    if reads.len() > 1 { SATagBuilder::setReadsAsSupplemental(reads)?; }
    Ok(())
}

pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
    run_sam(args, true, ARGS, execute)
}

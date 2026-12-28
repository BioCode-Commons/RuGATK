//! SplitNCigarReads.java. Preserve the input order of each split family and
//! use the mate corrections from the first traversal on the second pass.
#![allow(non_snake_case)]
use crate::{
    artificial_read_utils::createArtificialRead,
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
use std::{borrow::Cow, ffi::OsString, process::ExitCode};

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
        // The Java trim loops inspect the adjacent operator. A deletion-only
        // run at the outer boundary exhausts the list before the range check.
        if first == e.len() || second == 0 {
            let index = if first == e.len() { first as i32 } else { -1 };
            return Err(exception("java.lang.IndexOutOfBoundsException",
                format!("Index {index} out of bounds for length {}", e.len())));
        }
        return Err(exception("java.lang.IllegalArgumentException", format!(
            "Cannot split this read (might be an empty section between Ns, for example 1N1D1N): {cigar}"
        )));
    }
    Ok((first, second))
}

// For the MC attribute only the CIGAR of the first surviving section is
// used. The header supplies the reference index without fetching bases.
fn mateCigar(text: &str, header: Option<&SAMFileHeader>) -> HtsResult<String> {
    let cigar = Cigar::fromCigarString(text).map_err(|e| {
        // TextCigarCodec reads past the byte array when the last length
        // has no operator. Preserve the same distinction as SAMRecord.
        if e.starts_with("Index ") {
            exception("java.lang.ArrayIndexOutOfBoundsException", e)
        } else {
            exception("java.lang.IllegalArgumentException", e)
        }
    })?;
    let mate = createArtificialRead(header, cigar)?;
    let Some(first) = mate.firstSection else { return Ok(mate.cigar.to_string()); };
    let e = elements(&mate.cigar);
    let length = mate.readLength;
    // ReadClipper.clipByReferenceCoordinates checks start > stop before
    // ClippingOp's short-read guard. A terminal N or trimmed D can place
    // the right cut just beyond the last read base.
    let checkRightCut = |readEnd: i32, keptEnd: usize| -> HtsResult<()> {
        if length > 0 && readEnd == length && e.get(keptEnd).is_some_and(|op| op.length > 0) {
            let contig = SAMRecord::resolveNameFromIndex(0, header).map_err(sam_error)?;
            let last = 9999i32.wrapping_add(mate.cigar.getReferenceLength());
            return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException", format!(
                "START ({length}) > ({}) STOP -- this should never happen, please check read: default_read {contig}:10000-{last} (CIGAR: {})",
                length - 1, mate.cigar
            )));
        }
        Ok(())
    };

    let (_, keptEnd) = trimmed(&mate.cigar, &e, first.elements.start, first.elements.end)?;
    // An initial insertion alone has refStop < unclippedStart. Java returns
    // an empty read even if the original read was too short to soft clip.
    let empty = !e[..keptEnd].iter().any(|op| {
        op.length > 0 && (op.consumes_reference_bases || matches!(op.operator, b'H' | b'S'))
    });
    let from = first.bases.start;
    let to = first.bases.end;
    let clipped = if empty {
        Some(Cigar::new())
    } else {
        checkRightCut(to, keptEnd)?;
        if length <= 2 {
            None
        } else if to < length {
            let mut right = clipCigar(&e, to, length, b'S');
            if from > 0 {
                right = right.and_then(|ops| clipCigar(&ops, 0, from, b'S'));
            }
            Some(converted(right)?)
        } else if from > 0 {
            Some(converted(clipCigar(&e, 0, from, b'S'))?)
        } else {
            None
        }
    };

    // Java finishes each section before starting the next, including
    // the final run. Only the first result is retained for the MC tag.
    let mut start = first.elements.end + 1;
    let mut readEnd = to;
    for end in start..=e.len() {
        if end != e.len() && e[end].operator != b'N' {
            if e[end].consumes_read_bases {
                readEnd = readEnd.wrapping_add(e[end].length);
            }
            continue;
        }
        if hasMatch(&e[start..end]) {
            let (_, keptEnd) = trimmed(&mate.cigar, &e, start, end)?;
            checkRightCut(readEnd, keptEnd)?;
        }
        start = end + 1;
    }
    Ok(clipped.as_ref().unwrap_or(&mate.cigar).to_string())
}

// SAMRecordToGATKReadAdapter.getAttributeAsString decodes byte[] as UTF-8.
// Java treats an encoded surrogate as a single malformed subsequence.
fn decodeBytes(bytes: Vec<u8>) -> String {
    String::from_utf8(bytes).unwrap_or_else(|err| {
        let mut rest = err.as_bytes();
        let mut decoded = String::with_capacity(rest.len());
        while let Some(i) = rest.windows(2).position(|p| p[0] == 0xed && p[1] & 0xe0 == 0xa0) {
            decoded.push_str(&String::from_utf8_lossy(&rest[..i]));
            decoded.push(char::REPLACEMENT_CHARACTER);
            rest = &rest[i + 2..];
            if rest.first().is_some_and(|b| b & 0xc0 == 0x80) {
                rest = &rest[1..];
            }
        }
        decoded.push_str(&String::from_utf8_lossy(rest));
        decoded
    })
}

fn getAttributeAsString(value: &SAMTagValue) -> HtsResult<Cow<'_, str>> {
    use SAMTagValue as Tag;
    Ok(Cow::Owned(match value {
        Tag::String(s) => return Ok(Cow::Borrowed(s)),
        Tag::ByteArray(v) => decodeBytes(v.toVec()),
        Tag::Byte(v) => v.to_string(),
        Tag::Short(v) => v.to_string(),
        Tag::Integer(v) => v.to_string(),
        Tag::Long(v) => v.to_string(),
        Tag::Character(v) => String::from_utf16_lossy(&[*v]),
        Tag::Float(v) => rupicard_jdk::java::lang::double::floatToString(*v),
        Tag::ShortArray(_) | Tag::IntArray(_) | Tag::FloatArray(_) => {
            // Java array identity strings always start with '[' and cannot
            // decode as a CIGAR. Keep the diagnostic without an identity hash.
            return Err(exception("java.lang.IllegalArgumentException",
                format!("Malformed CIGAR string: {}", value.className())));
        }
    }))
}

fn splitNCigarRead(
    mut read: SAMRecord, manager: &mut OverhangFixingManager, secondary: bool,
) -> HtsResult<()> {
    // numCigarElements() in the adapter decodes the read before any MC
    // lookup. Neither mate correction below changes this read's CIGAR.
    let cigar = read.getCigar().map_err(sam_error)?;
    let split = (secondary || read.getFlags() & 0x100 == 0)
        && cigar.containsOperator(CigarOperator::N);
    if let Some(value) = read.getAttribute("MC").map_err(|e| exception(e.className(), e))? {
        let mc = getAttributeAsString(value)?;
        // A canonical single match is already the final MC. The bound
        // keeps the integer parser and its overflow checks on long inputs.
        let unchanged = mc.strip_suffix('M').is_some_and(|s| {
            (1..=8).contains(&s.len()) && !s.starts_with('0') && s.bytes().all(|b| b.is_ascii_digit())
        });
        let replacement = if unchanged {
            SAMRecord::resolveNameFromIndex(0, read.getHeader()).map_err(sam_error)?;
            match mc {
                Cow::Borrowed(_) => None,
                // Write the decoded tag as Z even when the CIGAR is unchanged.
                Cow::Owned(text) => Some(text),
            }
        } else {
            Some(mateCigar(&mc, read.getHeader())?)
        };
        if let Some(new) = replacement {
            read.setAttribute("MC", SAMTagValue::String(new)).map_err(|e| exception(e.className(), e))?;
        }
    }
    manager.setPredictedMateInformation(&mut read)?;
    if !split {
        return manager.addReadGroup(vec![read]);
    }
    let e = elements(read.getCigar().map_err(sam_error)?);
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

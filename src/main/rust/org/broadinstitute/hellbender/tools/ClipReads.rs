//! GATK 4.7.0.0 ClipReads. Statistics count each rule, including overlaps.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleReverseComplement,
    clipping_op_native::ClippingOp,
    clipping_representation::ClippingRepresentation,
    failure::{Failure, HtsResult},
    queryname_sam::{createSAMWriter, exception, sam_error, unsupported, writer_error},
    read_clipper_native::ReadClipper,
    read_walker_native::{mapped, sam::{run_sam, traverse_sam}},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        reference::ReferenceSequenceFileFactory,
        FactorySAMFileWriter, SAMFileHeader, SAMRecord, SAMTagValue,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use rupicard_jdk::java::{lang::throwable::JavaException, util::regex::pattern::Pattern};
use std::{
    collections::BTreeMap, ffi::OsString, fmt::Write as _, io::Write, process::ExitCode,
};

const ARGS: &[Spec<'static>] = &[
    Spec::new("output-statistics", "os", false, false),
    Spec::new("q-trimming-threshold", "QT", false, false),
    Spec::new("cycles-to-trim", "CT", false, false),
    Spec::new("clip-sequences-file", "XF", false, false),
    Spec::new("clip-sequence", "X", false, true),
    Spec::new("clip-representation", "CR", false, false),
    Spec::new("read", "read", false, false),
    Spec::new("clip-adapter", "CA", true, false),
    Spec::new("min-read-length-to-output", "", false, false),
];

struct SeqToClip {
    seq: String,
    revSeq: Vec<u8>,
    patterns: Option<(Pattern, Pattern)>,
}

#[derive(Default)]
struct ClippingData {
    nTotalReads: i64,
    nTotalBases: i64,
    nClippedReads: i64,
    nQClippedBases: i64,
    nRangeClippedBases: i64,
    nSeqClippedBases: i64,
    nAdapterClippedBases: i64,
    seqClipCounts: BTreeMap<String, i64>,
}

fn percent(n: i64, d: i64) -> String {
    crate::compare_matrix::fixedDigits(n as f64 * 100.0 / d as f64, 2)
}

impl ClippingData {
    fn toString(&self, clipAdapter: bool) -> String {
        let n = self.nQClippedBases + self.nRangeClippedBases
            + self.nSeqClippedBases + self.nAdapterClippedBases;
        let rule = "-".repeat(80);
        let mut s = format!("{rule}\n");
        let _ = writeln!(s, "Number of examined reads              {}", self.nTotalReads);
        let _ = writeln!(s, "Number of clipped reads               {}", self.nClippedReads);
        let _ = writeln!(s, "Percent of clipped reads              {}", percent(self.nClippedReads, self.nTotalReads));
        let _ = writeln!(s, "Number of examined bases              {}", self.nTotalBases);
        let _ = writeln!(s, "Number of clipped bases               {n}");
        let _ = writeln!(s, "Percent of clipped bases              {}", percent(n, self.nTotalBases));
        let _ = writeln!(s, "Number of quality-score clipped bases {}", self.nQClippedBases);
        let _ = writeln!(s, "Number of range clipped bases         {}", self.nRangeClippedBases);
        let _ = writeln!(s, "Number of sequence clipped bases      {}", self.nSeqClippedBases);
        for (seq, count) in &self.seqClipCounts {
            let _ = writeln!(s, "  {count:8} clip sites matching {seq}");
        }
        if clipAdapter {
            let _ = writeln!(s, "Number of adapter clipped bases       {}", self.nAdapterClippedBases);
        }
        let _ = writeln!(s, "{rule}");
        s
    }
}

struct ClipReads {
    writer: FactorySAMFileWriter<'static>,
    outputStats: Option<Box<dyn Write + Send>>,
    accumulator: ClippingData,
    clipper: ReadClipper,
    sequencesToClip: Vec<SeqToClip>,
    cyclesToClip: Vec<ClippingOp>,
    clippingRepresentation: ClippingRepresentation,
    qTrimmingThreshold: i32,
    minReadLength: i32,
    onlyDoRead: Option<String>,
    clipAdapter: bool,
    writeFailed: bool,
    bam: bool,
    warnMissingAdapter: bool,
    warnMinLength: bool,
}

fn intArg(args: &ParsedArguments<'_>, key: &str, default: i32) -> HtsResult<i32> {
    let Some(raw) = args.get(key) else { return Ok(default) };
    parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
    )))
}

fn cycles(raw: &str) -> HtsResult<Vec<ClippingOp>> {
    let error = || exception("java.lang.RuntimeException",
        format!("Badly formatted cyclesToClip argument: {raw}"));
    let text = raw.trim_end_matches(',');
    if !raw.is_empty() && text.is_empty() {
        return Ok(vec![]);
    }
    text.split(',').map(|part| {
        let mut fields = part.split('-');
        let mut next = || {
            let raw = fields.next().ok_or_else(error)?;
            Ok::<_,Failure>(parseInt(&JStr::from(raw)).map_err(|_| error())?.wrapping_sub(1))
        };
        let (start, stop) = (next()?, next()?);
        if start < 0 || stop < start {
            return Err(error());
        }
        Ok(ClippingOp { start, stop })
    }).collect()
}

fn log(level: &str, message: impl std::fmt::Display) {
    let date = rupicard_jdk::java::util::date::now_string();
    let time = date.split_ascii_whitespace().nth(3).unwrap_or_default();
    let ms = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default().subsec_millis();
    eprintln!("{time}.{ms:03} {level}  ClipReads - {message}");
}

fn commonToString(read: &SAMRecord) -> HtsResult<String> {
    let name = read.getReadName().unwrap_or("null");
    if !mapped(read) || read.getCigar().map_err(sam_error)?.getCigarElements().is_empty() {
        return Ok(format!("{name} UNMAPPED"));
    }
    Ok(format!("{name} {}:{}-{}", read.getReferenceName(), read.getAlignmentStart(),
        read.getAlignmentEnd().map_err(sam_error)?))
}

fn path(raw: &str) -> HtsResult<std::path::PathBuf> {
    HtsPath::new(raw)
        .and_then(|path| path.toPath().map(|s| s.to_owned()))
        .map_err(|e| Failure(2, e.to_string()))
}

#[track_caller]
fn pattern_error(e: JavaException) -> Failure {
    let text = e.message.as_ref().map(|s| s.to_string_lossy()).unwrap_or_default();
    exception(e.class, text)
}

fn addSeqToClip(sequences: &mut Vec<SeqToClip>, raw: &[u8]) -> HtsResult<()> {
    if !raw.is_ascii() {
        return Err(unsupported("ClipReads non-ASCII sequence"));
    }
    let seq = String::from_utf8_lossy(raw).into_owned();
    let revSeq = simpleReverseComplement(raw);
    let patterns = if !raw.is_empty() && raw.iter().all(u8::is_ascii_alphabetic) {
        None
    } else {
        let fwd = Pattern::compile_case_insensitive(&seq).map_err(pattern_error)?;
        let rev = Pattern::compile_case_insensitive(&String::from_utf8_lossy(&revSeq))
            .map_err(pattern_error)?;
        Some((fwd, rev))
    };
    sequences.push(SeqToClip { seq, revSeq, patterns });
    Ok(())
}

impl ClipReads {
    fn onTraversalStart(header: &SAMFileHeader, args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let clippingRepresentation = ClippingRepresentation::parse(
            args.get("clip-representation").unwrap_or("WRITE_NS")
        )?;
        let qTrimmingThreshold = intArg(args, "q-trimming-threshold", -1)?;
        let minReadLength = intArg(args, "min-read-length-to-output", 0)?;
        let verbosity = args.get("verbosity").unwrap_or("INFO");
        let info = matches!(verbosity, "DEBUG" | "INFO");
        let warn = info || verbosity == "WARNING";
        if info && qTrimmingThreshold >= 0 {
            log("INFO", format_args!("Creating Q-score clipper with threshold {qTrimmingThreshold}"));
        }
        let mut sequencesToClip = Vec::new();
        for seq in args.values("clip-sequence") {
            addSeqToClip(&mut sequencesToClip, seq.as_bytes())?;
            if info {
                let n = sequencesToClip.len();
                let rev = String::from_utf8_lossy(&sequencesToClip[n - 1].revSeq);
                log("INFO", format_args!("Creating sequence clipper CMDLINE-{n}: {seq}/{rev}"));
            }
        }
        if let Some(raw) = args.get("clip-sequences-file") {
            let file = path(raw)?;
            let mut reader = ReferenceSequenceFileFactory::getReferenceSequenceFile(&file)
                .map_err(|e| Failure(3, format!("{}\nRust source: {}:{}", e.toString(), file!(), line!())))?;
            while let Some(record) = reader.nextSequence().map_err(|e| Failure(3, format!("{}\nRust source: {}:{}", e.toString(), file!(), line!())))? {
                addSeqToClip(&mut sequencesToClip, record.getBases())?;
                if info {
                    let pattern = sequencesToClip.last().expect("added sequence");
                    log("INFO", format_args!("Creating sequence clipper {}: {}/{}",
                        record.getName(), pattern.seq, String::from_utf8_lossy(&pattern.revSeq)));
                }
            }
        }
        let cyclesToClip = args.get("cycles-to-trim").map(cycles).transpose()?.unwrap_or_default();
        if info {
            for op in &cyclesToClip {
                log("INFO", format_args!("Creating cycle clipper {}-{}", op.start, op.stop));
            }
        }
        let header = header.tryClone().map_err(|e| exception(e.className(), e))?;
        let mut writer = createSAMWriter("ClipReads", clippingRepresentation.presorted(), header, args)?;
        let mut accumulator = ClippingData::default();
        for sequence in &sequencesToClip {
            accumulator.seqClipCounts.insert(sequence.seq.clone(), 0);
        }
        let outputStats = if let Some(raw) = args.get("output-statistics") {
            match HtsPath::new(raw).and_then(|path| path.getOutputStream()) {
                Ok(stream) => Some(stream),
                Err(e) => {
                    // GATK opens the writer before statistics. Its closeTool
                    // still finalizes an empty alignment and index on failure.
                    writer.close().map_err(writer_error)?;
                    return Err(exception(e.className(), e));
                }
            }
        } else {
            None
        };
        Ok(Self {
            writer,
            outputStats,
            accumulator,
            clipper: ReadClipper::default(),
            sequencesToClip,
            cyclesToClip,
            clippingRepresentation,
            qTrimmingThreshold,
            minReadLength,
            onlyDoRead: args.get("read").map(str::to_owned),
            clipAdapter: args.get("clip-adapter") == Some("true"),
            writeFailed: false,
            bam: args.get("output").is_some_and(|s| s.to_ascii_lowercase().ends_with(".bam")),
            warnMissingAdapter: warn,
            warnMinLength: warn && minReadLength > 0,
        })
    }

    fn apply(&mut self, mut read: SAMRecord) -> HtsResult<()> {
        if self.onlyDoRead.as_deref().is_some_and(|name| Some(name) != read.getReadName()) {
            return Ok(());
        }
        if matches!(self.clippingRepresentation,
            ClippingRepresentation::HARDCLIP_BASES | ClippingRepresentation::REVERT_SOFTCLIPPED_BASES)
        {
            ClippingOp::applyRevertSoftClippedBases(&mut read)?;
        }
        let validQualityBytes = self.clipBadQualityScores(&read)?;
        self.clipCycles(&read);
        self.clipSequences(&read)?;
        if self.clipAdapter {
            self.clipAdapter(&mut read)?;
        }
        self.accumulate(read, validQualityBytes)
    }

    fn clipBadQualityScores(&mut self, read: &SAMRecord) -> HtsResult<bool> {
        let len = read.getReadLength();
        let reverse = read.getReadNegativeStrandFlag();
        let quals = match read.pending_bam_qualities() {
            Some(raw) => raw,
            None => read.tryGetBaseQualities().map_err(sam_error)?.unwrap_or_default(),
        };
        if quals.len() < len as usize {
            let index = if reverse { quals.len() } else { len as usize - 1 };
            return Err(exception("java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {index} out of bounds for length {}", quals.len())));
        }
        // For valid scores a negative threshold cannot reach a nonnegative
        // suffix sum. Fall through when Java i32 arithmetic could wrap.
        if self.qTrimmingThreshold < 0
            && (i64::from(self.qTrimmingThreshold) - 127) * i64::from(len) >= i64::from(i32::MIN)
            && quals.iter().all(|q| *q <= i8::MAX as u8)
        {
            return Ok(true);
        }
        // The first accepted sum is nonnegative, so 0 is an inclusive
        // lower bound even before we have a clip point. Traverse the
        // slice in machine cycle order without recomputing a strand index.
        let (mut clipSum, mut lastMax, mut clipPoint) = (0i32, 0, -1);
        // Java rejects a negative signed quality on a setter. Carry the
        // sign bit out of this scan so the fast writer need not rescan it.
        let mut bits = 0u8;
        let mut visit = |(index, &q): (usize, &u8)| {
            bits |= q;
            clipSum = clipSum.wrapping_add(self.qTrimmingThreshold.wrapping_sub(i32::from(q as i8)));
            if clipSum >= lastMax {
                lastMax = clipSum;
                clipPoint = index as i32;
            }
        };
        let positions = quals[..len as usize].iter().enumerate();
        if reverse {
            positions.for_each(&mut visit);
        } else {
            positions.rev().for_each(&mut visit);
        }
        if clipPoint != -1 {
            let op = if reverse {
                ClippingOp { start: 0, stop: clipPoint }
            } else {
                ClippingOp { start: clipPoint, stop: len - 1 }
            };
            self.clipper.addOp(op);
            self.accumulator.nQClippedBases += i64::from(op.getLength());
        }
        Ok(bits <= i8::MAX as u8)
    }

    fn clipCycles(&mut self, read: &SAMRecord) {
        let len = read.getReadLength();
        for op in &self.cyclesToClip {
            if op.start < len {
                let stop = op.stop.min(len - 1);
                let range = if read.getReadNegativeStrandFlag() {
                    ClippingOp { start: len - stop - 1, stop: len - op.start - 1 }
                } else {
                    ClippingOp { start: op.start, stop }
                };
                self.clipper.addOp(range);
                self.accumulator.nRangeClippedBases += i64::from(range.getLength());
            }
        }
    }

    fn clipSequences(&mut self, read: &SAMRecord) -> HtsResult<()> {
        if self.sequencesToClip.is_empty() {
            return Ok(());
        }
        let bases = read.tryGetReadBases().map_err(sam_error)?.unwrap_or_default();
        for pattern in &self.sequencesToClip {
            if let Some((fwd, rev)) = &pattern.patterns {
                let regex = if read.getReadNegativeStrandFlag() { rev } else { fwd };
                let mut total = 0i64;
                regex.find_all_ascii(bases, |start, end| {
                    self.clipper.addOp(ClippingOp { start: start as i32, stop: end as i32 - 1 });
                    total += (end - start) as i64;
                }).map_err(pattern_error)?;
                self.accumulator.nSeqClippedBases += total;
                *self.accumulator.seqClipCounts.get_mut(&pattern.seq).expect("registered sequence")
                    += total;
                continue;
            }
            let seq = if read.getReadNegativeStrandFlag() {
                pattern.revSeq.as_slice()
            } else {
                pattern.seq.as_bytes()
            };
            let mut pos = 0;
            while let Some(offset) = bases[pos..].windows(seq.len())
                .position(|s| s.eq_ignore_ascii_case(seq))
            {
                let start = pos + offset;
                pos = start + seq.len();
                self.clipper.addOp(ClippingOp { start: start as i32, stop: pos as i32 - 1 });
                self.accumulator.nSeqClippedBases += seq.len() as i64;
                *self.accumulator.seqClipCounts.get_mut(&pattern.seq).expect("registered sequence")
                    += seq.len() as i64;
            }
        }
        Ok(())
    }

    fn clipAdapter(&mut self, read: &mut SAMRecord) -> HtsResult<()> {
        let len = read.getReadLength();
        let xf = intTag(read, "XF")?;
        let xt = intTag(read, "XT")?;
        if self.warnMissingAdapter && xf.is_none() && xt.is_none() {
            log("WARN", format_args!(
                "clipAdapter requested, yet neither XF nor XT attributes found. first read: {}",
                commonToString(read)?
            ));
            self.warnMissingAdapter = false;
        }
        if xf == Some(0) && xt == Some(0) {
            self.clipper.addOp(ClippingOp { start: 0, stop: len });
            self.accumulator.nAdapterClippedBases += i64::from(len);
            return Ok(());
        }
        if let Some(x) = xt.filter(|x| *x <= len) {
            self.clipper.addOp(ClippingOp { start: x.wrapping_sub(1), stop: len });
            addAdapterTag(read, "tm")?;
            self.accumulator.nAdapterClippedBases += i64::from(len.wrapping_sub(x).wrapping_add(1));
        }
        if let Some(x) = xf.filter(|x| *x > 1) {
            self.clipper.addOp(ClippingOp { start: 0, stop: x - 2 });
            addAdapterTag(read, "tf")?;
            self.accumulator.nAdapterClippedBases += i64::from(x);
        }
        Ok(())
    }

    fn accumulate(&mut self, mut read: SAMRecord, validQualityBytes: bool) -> HtsResult<()> {
        let len = read.getReadLength();
        let clipped = self.clipper.clipRead(&mut read, self.clippingRepresentation, self.bam, validQualityBytes)?;
        if self.warnMinLength && read.getReadPairedFlag() {
            log("WARN", format_args!(
                "Limit on the read length is not implemented for PE reads. continuing anyway. first read:{}",
                commonToString(&read)?
            ));
            self.warnMinLength = false;
        }
        if read.getReadLength() >= self.minReadLength {
            if let Err(e) = self.writer.addAlignment(read) {
                self.writeFailed = true;
                return Err(writer_error(e));
            }
        }
        self.accumulator.nTotalReads += 1;
        self.accumulator.nTotalBases += i64::from(len);
        if clipped {
            self.accumulator.nClippedReads += 1;
        }
        Ok(())
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        if self.writeFailed {
            return Ok(());
        }
        self.writer.close().map_err(writer_error)
    }
}

fn intTag(read: &SAMRecord, tag: &str) -> HtsResult<Option<i32>> {
    let mismatch = || exception(
        "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch",
        format!("Attribute {tag} not of (or convertible to) type integer"),
    );
    let Some(value) = read.getAttribute(tag).map_err(|e| exception(e.className(), e))? else {
        return Ok(None);
    };
    Ok(Some(match value {
        SAMTagValue::Integer(n) => *n,
        SAMTagValue::Short(n) => i32::from(*n),
        SAMTagValue::Byte(n) => i32::from(*n),
        SAMTagValue::Long(n) => i32::try_from(*n).map_err(|_| mismatch())?,
        SAMTagValue::String(n) => parseInt(&JStr::from(n.as_str())).map_err(|_| mismatch())?,
        SAMTagValue::Character(c) => parseInt(&JStr::from(String::from_utf16_lossy(&[*c]).as_str()))
            .map_err(|_| mismatch())?,
        _ => return Err(mismatch()),
    }))
}

fn addAdapterTag(read: &mut SAMRecord, tag: &str) -> HtsResult<()> {
    let mut text = match read.getAttribute(tag).map_err(|e| exception(e.className(), e))? {
        None => String::new(),
        Some(SAMTagValue::String(s)) => s.clone(),
        Some(SAMTagValue::Character(c)) => String::from_utf16_lossy(&[*c]),
        Some(SAMTagValue::Integer(n)) => n.to_string(),
        Some(SAMTagValue::Short(n)) => n.to_string(),
        Some(SAMTagValue::Byte(n)) => n.to_string(),
        Some(SAMTagValue::Long(n)) => n.to_string(),
        _ => return Err(unsupported("ClipReads non-text adapter tag")),
    };
    if !text.contains('A') {
        text.push('A');
        read.setAttribute(tag, Some(SAMTagValue::String(text)))
            .map_err(|e| exception(e.className(), e))?;
    }
    Ok(())
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    intArg(args, "q-trimming-threshold", -1)?;
    ClippingRepresentation::parse(args.get("clip-representation").unwrap_or("WRITE_NS"))?;
    intArg(args, "min-read-length-to-output", 0)?;
    let mut finished = None;
    traverse_sam(
        args,
        &["WellformedReadFilter"],
        |header| ClipReads::onTraversalStart(header, args),
        ClipReads::apply,
        |tool| {
            tool.closeTool()?;
            finished = Some((std::mem::take(&mut tool.accumulator),
                tool.outputStats.take(), tool.clipAdapter));
            Ok(())
        },
    )?;
    if let Some((data, mut output, adapter)) = finished {
        let summary = data.toString(adapter);
        if let Some(f) = output.as_mut() {
            f.write_all(summary.as_bytes()).map_err(|e| Failure(2, e.to_string()))?;
        }
        println!("Tool returned:\n{summary}");
    }
    Ok(())
}

pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
    run_sam(args, false, ARGS, execute)
}

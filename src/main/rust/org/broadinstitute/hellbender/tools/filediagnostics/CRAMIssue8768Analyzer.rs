//! GATK 4.7.0.0 CRAMIssue8768Analyzer.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::gatk_path::GATKPath;
use ruhtsjdk::htsjdk::samtools::{
    cram::{
        build::{CRAMReferenceRegion, CramIO},
        io::{CountingInputStream, CramInput, InputStreamUtils},
        r#ref::{ReferenceContext, ReferenceSource},
        structure::{
            AlignmentContext, CRAMCompressionRecord, CompressorCache, Container, CramHeader, Slice,
        },
    },
    util::SequenceUtil,
    SAMFileHeader, ValidationStringency,
};
use rupicard_jdk::java::lang::double;
use std::{
    fmt::Display,
    fs::File,
    io::{self, BufReader, BufWriter, Write},
    path::Path,
    sync::Arc,
};

struct ContainerStats {
    containerOrdinal: i32,
    isBad: bool,
    alignmentContext: AlignmentContext,
    misMatchCount: i64,
    misMatchRate: f64,
}
struct BadContig {
    contigName: String,
    badContainers: Vec<ContainerStats>,
}
pub(crate) struct CRAMIssue8768Analyzer<'a> {
    inputPath: Option<&'a GATKPath<'a>>,
    outputStream: File,
    referenceSource: ReferenceSource<'static>,
    compressorCache: CompressorCache,
    verbose: bool,
    echoToConsole: bool,
    mismatchRateThreshold: f64,
    tsvOutputPath: Option<GATKPath<'a>>,
    retCode: i32,
}

const RUNTIME: &str = "java.lang.RuntimeException";
const IO: &str = "htsjdk.samtools.util.RuntimeIOException";

#[track_caller]
fn null_path(field: &str) -> Failure {
    exception(
        "java.lang.NullPointerException",
        format!(r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "{field}" is null"#),
    )
}

#[track_caller]
fn exception(class: &str, message: impl Display) -> Failure {
    Failure(
        3,
        format!(
            "{class}: {message}\nRust source: {}",
            std::panic::Location::caller()
        ),
    )
}
#[track_caller]
pub(crate) fn file_error(class: &str, path: &str, e: io::Error) -> Failure {
    let cause = match e.kind() {
        io::ErrorKind::NotFound => format!("java.nio.file.NoSuchFileException: {path}"),
        io::ErrorKind::PermissionDenied => format!("java.nio.file.AccessDeniedException: {path}"),
        io::ErrorKind::IsADirectory => {
            format!("java.nio.file.FileSystemException: {path}: Is a directory")
        }
        _ => format!("java.io.IOException: {e}"),
    };
    exception(class, cause)
}

// java.util.Base64 basic alphabet, with padding. A CRAM id is exactly 20 bytes.
pub(crate) fn encode_id(id: &[u8; 20]) -> String {
    let digits = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(28);
    for part in id.chunks(3) {
        let (a, b) = (part[0], part[1]);
        let c = part.get(2).copied().unwrap_or(0);
        out.push(digits[(a >> 2) as usize] as char);
        out.push(digits[(((a & 3) << 4) | (b >> 4)) as usize] as char);
        out.push(digits[(((b & 15) << 2) | (c >> 6)) as usize] as char);
        out.push(if part.len() == 3 {
            digits[(c & 63) as usize] as char
        } else {
            '='
        });
    }
    out
}

// Stream.mapToDouble(...).sum() with the JDK 17 compensation and infinity fallback.
fn sum(rates: impl Iterator<Item = f64>) -> f64 {
    let (mut total, mut comp, mut simple) = (0.0, 0.0, 0.0);
    for value in rates {
        let add = value - comp;
        let next = total + add;
        comp = (next - total) - add;
        total = next;
        simple += value;
    }
    let result = total - comp;
    if result.is_nan() && simple.is_infinite() {
        simple
    } else {
        result
    }
}

// String.format("%f") rounds the sequence of decimal digits half up.
fn fixed(value: f64, places: usize) -> String {
    let raw = double::toString(value);
    if !value.is_finite() {
        return raw;
    }
    let positive = raw.trim_start_matches('-');
    let (m, exp) = positive
        .split_once('E')
        .map_or((positive, 0), |(m, e)| (m, e.parse::<i32>().unwrap()));
    let point = m.find('.').unwrap_or(m.len()) as i32 + exp;
    let mut digits = m.bytes().filter(|&b| b != b'.');
    let mut out = Vec::new();
    let end = point + places as i32;
    for pos in 0.min(point - 1)..end {
        out.push(if pos < 0 {
            b'0'
        } else {
            digits.next().unwrap_or(b'0')
        });
    }
    if end >= 0 && digits.next().is_some_and(|d| d >= b'5') {
        let mut carry = true;
        for d in out.iter_mut().rev() {
            if *d < b'9' {
                *d += 1;
                carry = false;
                break;
            }
            *d = b'0';
        }
        if carry {
            out.insert(0, b'1');
        }
    }
    out.insert(out.len() - places, b'.');
    if value.is_sign_negative() {
        out.insert(0, b'-');
    }
    String::from_utf8(out).expect("decimal digits")
}

fn tsv_field(s: &str) -> String {
    if s.contains(['\t', '\r', '\n', '\\', '"']) {
        format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
    } else {
        s.into()
    }
}

impl<'a> CRAMIssue8768Analyzer<'a> {
    pub(crate) fn new(
        inputPath: Option<&'a GATKPath<'a>>,
        textOutputPath: Option<GATKPath<'_>>,
        tsvOutputPath: Option<GATKPath<'a>>,
        referencePath: Option<GATKPath<'_>>,
        mismatchRateThreshold: f64,
        verbose: bool,
        echoToConsole: bool,
    ) -> HtsResult<Self> {
        let referencePath = referencePath.ok_or_else(|| null_path("referencePath"))?;
        let referenceSource = ReferenceSource::fromPath(referencePath.toPath()?)
            .map_err(|e| exception("htsjdk.samtools.SAMException", e))?;
        let outputPath = textOutputPath.ok_or_else(|| null_path("this.outputPath"))?;
        let path = outputPath.toPath()?;
        let outputStream = File::create(path).map_err(|e| file_error(IO, &path.to_string_lossy(), e))?;
        Ok(Self {
            inputPath,
            outputStream,
            referenceSource,
            compressorCache: CompressorCache::new(),
            verbose,
            echoToConsole,
            mismatchRateThreshold,
            tsvOutputPath,
            retCode: 0,
        })
    }
    pub(crate) fn close(&mut self) -> HtsResult<()> {
        self.outputStream.flush().map_err(|e| exception(RUNTIME, e))
    }
    pub(crate) fn getRetCode(&self) -> i32 {
        self.retCode
    }
    fn emitln(&mut self, s: &str) -> HtsResult<()> {
        writeln!(self.outputStream, "{s}").map_err(|e| exception(RUNTIME, e))
    }
    fn report(&mut self, s: &str) -> HtsResult<()> {
        self.emitln(s)?;
        if self.echoToConsole {
            println!("{s}");
        }
        Ok(())
    }
    fn filename(&self) -> HtsResult<&str> {
        let input = self.inputPath.ok_or_else(|| null_path("this.inputPath"))?;
        Ok(input.toPath()?
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or(input.getRawInputString()))
    }

    pub(crate) fn doAnalysis(&mut self) -> HtsResult<()> {
        const NUMBER_OF_GOOD_CONTAINERS_PER_CONTIG_TO_REPORT: i32 = 4;
        let mut badContigs = Vec::new();
        let mut goodContainers = Vec::new();
        let mut badContainersForContig = Vec::new();
        let mut ordinal = 0i32;
        let mut good_count = 0;
        let mut previous: Option<AlignmentContext> = None;
        let inputPath = self.inputPath.ok_or_else(|| null_path("this.inputPath"))?;
        let path = inputPath.toPath()?;
        let input = File::open(path).map_err(|e| file_error(IO, &path.to_string_lossy(), e))?;
        let mut stream =
            CountingInputStream::new(InputStreamUtils::fromReader(BufReader::new(input)));
        let version = self.analyzeCRAMHeader(&mut stream)?.getCRAMVersion();
        let header = Arc::new(
            Container::readSAMFileHeaderContainer(&version, &mut stream, Some(inputPath.getRawInputString()))
                .map_err(|e| exception(IO, e))?,
        );
        loop {
            let offset = stream.getCount();
            let container = Container::fromInputStream(&version, &mut stream, offset)
                .map_err(|e| exception(IO, e))?;
            ordinal = ordinal.wrapping_add(1);
            if self.isForeignCRAM(&container)? {
                return Ok(());
            }
            let context = container.getAlignmentContext();
            let first =
                previous.is_none_or(|p| p.getReferenceContext() != context.getReferenceContext());
            if first {
                if let Some(prev) = previous {
                    if !badContainersForContig.is_empty() {
                        Self::recordContigStats(
                            &mut badContigs,
                            std::mem::take(&mut badContainersForContig),
                            prev,
                        )?;
                    }
                }
                ordinal = 1;
                self.recordContainerStats(
                    &mut goodContainers,
                    false,
                    &container,
                    ordinal,
                    &header,
                )?;
                good_count = 1;
            } else if previous.is_some_and(|p| {
                p.getReferenceContext().isMappedSingleRef() && p.getAlignmentStart() == 1
            }) {
                self.recordContainerStats(
                    &mut badContainersForContig,
                    true,
                    &container,
                    ordinal,
                    &header,
                )?;
            } else if self.verbose || good_count < NUMBER_OF_GOOD_CONTAINERS_PER_CONTIG_TO_REPORT {
                self.recordContainerStats(
                    &mut goodContainers,
                    false,
                    &container,
                    ordinal,
                    &header,
                )?;
                good_count += 1;
            }
            previous = Some(context);
            if container.isEOF() {
                break;
            }
        }
        drop(stream);
        self.retCode = self.printTextResults(&badContigs, &goodContainers)?;
        if let Some(path) = &self.tsvOutputPath {
            self.printTSVResults(&badContigs, &goodContainers, path.toPath()?, &header)?;
        }
        Ok(())
    }

    fn analyzeCRAMHeader(&mut self, input: &mut impl CramInput) -> HtsResult<CramHeader> {
        let header = CramIO::readCramHeader(input).map_err(|e| exception(RUNTIME, e))?;
        self.emitln(&format!("CRAM File Name: {}", self.filename()?))?;
        self.emitln(&format!(
            "CRAM Version: {}",
            header.getCRAMVersion().toString()
        ))?;
        self.emitln(&format!("CRAM ID Contents: {}", encode_id(header.getId())))?;
        Ok(header)
    }
    fn isForeignCRAM(&mut self, container: &Container) -> HtsResult<bool> {
        let slices = container.getSlices();
        if slices.len() > 1 {
            self.emitln(
                "Multi-slice container detected. This file was not written by GATK or Picard.",
            )?;
            return Ok(true);
        }
        if container
            .getAlignmentContext()
            .getReferenceContext()
            .isMappedSingleRef()
            && container
                .getCompressionHeader()
                .is_some_and(|h| !h.isReferenceRequired())
        {
            self.emitln(
                "Reference-less container detected. This file was not written by GATK or Picard.",
            )?;
            return Ok(true);
        }
        for slice in slices {
            let id = slice.getEmbeddedReferenceContentID();
            if id != Slice::EMBEDDED_REFERENCE_ABSENT_CONTENT_ID {
                self.emitln(&format!("Embedded reference block (ID {id}) detected. This file was not written by GATK or Picard."))?;
                return Ok(true);
            }
        }
        Ok(false)
    }
    fn recordContainerStats(
        &mut self,
        list: &mut Vec<ContainerStats>,
        isBad: bool,
        container: &Container,
        containerOrdinal: i32,
        header: &Arc<SAMFileHeader>,
    ) -> HtsResult<()> {
        let alignmentContext = container.getAlignmentContext();
        if alignmentContext.getReferenceContext().isMappedSingleRef() {
            // 4.7.0.0 reports *total bases* under the label "Count".
            let (misMatchCount, misMatchRate) =
                self.analyzeContainerBaseMismatches(container, header)?;
            list.push(ContainerStats {
                containerOrdinal,
                isBad,
                alignmentContext,
                misMatchCount,
                misMatchRate,
            });
        }
        Ok(())
    }
    fn recordContigStats(
        list: &mut Vec<BadContig>,
        badContainers: Vec<ContainerStats>,
        previous: AlignmentContext,
    ) -> HtsResult<()> {
        let contigName = previous.getReferenceContext().toString();
        if list.iter().any(|c| c.contigName == contigName) {
            return Err(exception(
                "java.lang.IllegalStateException",
                format!("Attempt to add a bad contig ({contigName}) more than once"),
            ));
        }
        list.push(BadContig {
            contigName,
            badContainers,
        });
        Ok(())
    }
    fn analyzeContainerBaseMismatches(
        &mut self,
        container: &Container,
        header: &Arc<SAMFileHeader>,
    ) -> HtsResult<(i64, f64)> {
        let dictionary = header.getSequenceDictionary();
        let mut region = CRAMReferenceRegion::new(&mut self.referenceSource, dictionary);
        let mode = ValidationStringency::LENIENT;
        let decode_error = |e: io::Error| exception("java.lang.IllegalArgumentException", e);
        // Keep the complete CRAM decode, reference checks and normalization.
        // A single slice can retain its buffers for the entire mismatch pass.
        // Multiple slices use the normal conversion order between slices.
        let normalized = match container.getSlices() {
            [slice] if container.getContainerHeader().getNumberOfRecords() >= 0 => {
                let mut rows = slice
                    .deserializeCRAMRecords(&mut self.compressorCache, mode)
                    .map_err(decode_error)?;
                slice
                    .normalizeCRAMRecords(&mut rows, &mut region)
                    .map_err(decode_error)?;
                Some(rows)
            }
            _ => None,
        };
        let materialize =
            |row: &CRAMCompressionRecord| -> HtsResult<ruhtsjdk::htsjdk::samtools::SAMRecord> {
                let mut read = row
                    .toSAMRecord(header.clone())
                    .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
                read.setValidationStringency(mode);
                Ok(read)
            };
        // An unmapped mate can be placed among thousands of mapped reads.
        // Preserve conversion errors in input order and materialize only the
        // reads for which the borrowed representation is unavailable.
        enum Alignment<'a> {
            Fields(&'a [u8], &'a ruhtsjdk::htsjdk::samtools::Cigar, i32),
            Full(Box<ruhtsjdk::htsjdk::samtools::SAMRecord>),
        }
        let mut projected = Vec::new();
        let records = if let Some(rows) = &normalized {
            projected.reserve(rows.len());
            for row in rows {
                projected.push(match row.tryAlignmentForMismatchCount(header) {
                    Some((seq, cigar, start)) => Alignment::Fields(seq, cigar, start),
                    None => Alignment::Full(Box::new(materialize(row)?)),
                });
            }
            Vec::new()
        } else {
            container
                .getSAMRecords(mode, &mut region, &mut self.compressorCache, header.clone())
                .map_err(decode_error)?
        };
        let id = container
            .getAlignmentContext()
            .getReferenceContext()
            .getReferenceContextID();
        let record = dictionary
            .getSequenceByIndex(id)
            .ok_or("Missing CRAM reference sequence")?;
        // Borrow the same complete contig as fetchReferenceBases(id); do not
        // copy its byte array for each sampled container.
        let shared = self
            .referenceSource
            .getSharedReferenceBases(record, true)
            .map_err(|e| exception(IO, e))?
            .ok_or("Missing CRAM reference bases")?;
        let bases = shared.borrow();
        let (mut total, mut mismatches) = (0i64, 0i64);
        if let Some(rows) = &normalized {
            for (row, alignment) in rows.iter().zip(projected) {
                let read = match alignment {
                    Alignment::Fields(seq, cigar, start) => {
                        if let Some(n) =
                            SequenceUtil::tryCountMismatchesFromCigar(seq, cigar, start, &bases)
                        {
                            total += i64::from(seq.len() as i32);
                            mismatches += i64::from(n);
                            continue;
                        }
                        Box::new(materialize(row)?)
                    }
                    Alignment::Full(read) => read,
                };
                total += i64::from(read.getReadLength());
                mismatches += i64::from(
                    SequenceUtil::countMismatches(&read, &bases)
                        .map_err(|e| exception(e.className(), e))?,
                );
            }
        }
        for read in records {
            total += read.getReadLength() as i64;
            mismatches += SequenceUtil::countMismatches(&read, &bases)
                .map_err(|e| exception(e.className(), e))? as i64;
        }
        Ok((total, mismatches as f64 / total as f64))
    }

    fn printTextResults(&mut self, bad: &[BadContig], good: &[ContainerStats]) -> HtsResult<i32> {
        let result = if bad.is_empty() {
            "\n**********************NO CORRUPT CONTAINERS DETECTED**********************"
        } else {
            "\n**********************!!!!!Possible CORRUPT CONTAINERS DETECTED!!!!!**********************:\n"
        };
        self.emitln(result)?;
        println!("{result}");
        let rates = |records: &[ContainerStats]| sum(records.iter().map(|s| s.misMatchRate));
        let average = rates(good) / good.len() as f64;
        self.report(&format!(
            "Average mismatch rate for presumed good containers: {}",
            fixed(average, 6)
        ))?;
        let detail = |s: &ContainerStats| {
            format!(
                "  Ordinal: {} ({}) Mismatch Rate/Count: {}/{}",
                s.containerOrdinal,
                s.alignmentContext,
                fixed(s.misMatchRate, 6),
                s.misMatchCount
            )
        };
        if !bad.is_empty() {
            let n: usize = bad.iter().map(|b| b.badContainers.len()).sum();
            let average = sum(bad.iter().map(|b| rates(&b.badContainers))) / n as f64;
            self.report(&format!(
                "Average mismatch rate for suspected bad containers: {}",
                fixed(average, 6)
            ))?;
            if average > self.mismatchRateThreshold {
                self.report(&format!("The average base mismatch rate of {} for suspected bad containers exceeds the threshold rate of {}, and indicates this file may be corrupt.",
                    fixed(average,6),fixed(self.mismatchRateThreshold,2)))?;
            }
            self.emitln("\nSuspected CORRUPT Containers:")?;
            for s in bad.iter().flat_map(|b| &b.badContainers) {
                self.report(&detail(s))?;
            }
        }
        self.emitln("\nPresumed GOOD Containers:")?;
        let mut last = ReferenceContext::UNINITIALIZED_REFERENCE_ID;
        for s in good {
            let id = s
                .alignmentContext
                .getReferenceContext()
                .getReferenceContextID();
            if last != ReferenceContext::UNINITIALIZED_REFERENCE_ID && last != id {
                self.report("")?;
            }
            last = id;
            self.report(&detail(s))?;
        }
        Ok(i32::from(!bad.is_empty()))
    }

    fn printTSVResults(
        &self,
        bad: &[BadContig],
        good: &[ContainerStats],
        path: &Path,
        header: &SAMFileHeader,
    ) -> HtsResult<()> {
        let filename = tsv_field(self.filename()?);
        let write = || -> io::Result<()> {
            let mut out = BufWriter::new(File::create(path)?);
            let composeLine = |out: &mut BufWriter<File>, s: &ContainerStats| -> io::Result<()> {
                let ctx = s.alignmentContext;
                let id = ctx.getReferenceContext().getReferenceContextID();
                let name = header
                    .getSequenceDictionary()
                    .getSequenceByIndex(id)
                    .and_then(|seq| seq.getSequenceName())
                    .ok_or_else(|| io::Error::other("No CRAM sequence name"))?;
                writeln!(
                    out,
                    "{filename}\t{}\t{}\t{}\t{}\t{}\t{}",
                    tsv_field(name),
                    s.containerOrdinal,
                    i32::from(s.isBad),
                    double::toString(s.misMatchRate),
                    ctx.getAlignmentStart(),
                    ctx.getAlignmentSpan()
                )
            };
            writeln!(out,"file_name\tcontig_name\tcontainer_ordinal\tcontainer_is_bad\tmismatch_rate\talignment_start\talignment_span")?;
            if bad.is_empty() {
                writeln!(out, "#No bad containers detected")?;
            } else {
                writeln!(out, "#Bad containers:")?;
                for s in bad.iter().flat_map(|b| &b.badContainers) {
                    composeLine(&mut out, s)?;
                }
            }
            if good.is_empty() {
                writeln!(out, "#No good mapped containers detected")?;
            } else {
                writeln!(out, "#Good containers:")?;
                for s in good {
                    composeLine(&mut out, s)?;
                }
            }
            out.flush()
        };
        write().map_err(|e| file_error(RUNTIME, &path.to_string_lossy(), e))
    }
}

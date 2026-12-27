//! SVFastqUtils: reads and their alignment descriptions in FASTQ orientation.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::mapped,
    sv_alignment_interval::{AlignmentInterval, SA_TAG_INTERVAL_SEPARATOR_STR},
    template_fragment_ordinal::TemplateFragmentOrdinal,
};
use ruhtsjdk::htsjdk::samtools::{util::SequenceUtil, Cigar, CigarOperator, SAMRecord, SAMTag, SAMUtils};
use std::{fmt, io::{BufRead, Write}};

pub const HEADER_PREFIX_CHR: char = '@';
pub const FRAGMENT_NUMBER_SEPARATOR_CHR: char = '/';
pub const HEADER_FIELD_SEPARATOR_CHR: char = '\t';
pub const HEADER_FIELD_LIST_SEPARATOR_STR: &str = SA_TAG_INTERVAL_SEPARATOR_STR;
const MAPPING_FIELD_EQUAL_TO: &str = "mapping=";
const UNMAPPED_STR: &str = "*";

fn error(message: impl fmt::Display) -> Failure {
    Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"))
}

fn invalid(message: impl fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

#[derive(Clone, Debug)]
pub struct Mapping {
    intervals: Vec<AlignmentInterval>,
}

fn parseIntervals(text: &str) -> HtsResult<Vec<AlignmentInterval>> {
    text.split(HEADER_FIELD_LIST_SEPARATOR_STR)
        .filter(|s| !s.is_empty())
        .map(AlignmentInterval::fromSATag)
        .collect()
}

impl Mapping {
    pub fn fromString(text: &str) -> HtsResult<Self> {
        let intervals = if text == UNMAPPED_STR { Vec::new() } else { parseIntervals(text)? };
        Ok(Self { intervals })
    }

    pub fn fromRead(read: &SAMRecord) -> HtsResult<Self> {
        if !mapped(read) {
            return Ok(Self { intervals: Vec::new() });
        }
        let supplementary = read.getSupplementaryAlignmentFlag();
        let mut intervals = match read.getStringAttribute(SAMTag::SA).map_err(invalid)? {
            None if supplementary => return Err(error(
                "a supplementary alignment read record must supply a SA tag. Perhaps this constraint isn't satisfied by the aligner used to produce the record"
            )),
            None => Vec::new(),
            Some(tag) => parseIntervals(tag)?,
        };
        if supplementary && intervals.is_empty() {
            return Err(error("the SA tag on a supplementary read record does not have alignments, perhaps this constraint is not satisfied by the aligner used to generate these records"));
        }
        intervals.insert(usize::from(supplementary), AlignmentInterval::fromRead(read)?);
        if intervals[0].cigarAlong5to3DirectionOfContig.containsOperator(CigarOperator::H) {
            return Err(error("the interval/cigar of a non-supplementary record must not contain hard-clips, perhaps this constraint is not satisfied by the aligner used to generate these records"));
        }
        Ok(Self { intervals })
    }

    pub fn isMapped(&self) -> bool {
        !self.intervals.is_empty()
    }
    pub fn getPrimaryInterval(&self) -> Option<&AlignmentInterval> {
        self.intervals.first()
    }
    pub fn getSupplementaryIntervals(&self) -> &[AlignmentInterval] {
        self.intervals.get(1..).unwrap_or_default()
    }
    pub fn getAllIntervals(&self) -> &[AlignmentInterval] {
        &self.intervals
    }
    pub fn getContig(&self) -> Option<&str> {
        self.getPrimaryInterval().map(|x| x.referenceSpan.getContig())
    }
    pub fn getStart(&self) -> i32 {
        self.getPrimaryInterval().map_or(0, |x| x.referenceSpan.getStart())
    }
    pub fn getEnd(&self) -> i32 {
        self.getPrimaryInterval().map_or(0, |x| x.referenceSpan.getEnd())
    }
    pub fn getCigar(&self) -> Cigar {
        self.getPrimaryInterval().map_or_else(Cigar::new, AlignmentInterval::cigarAlongReference)
    }
    pub fn isForwardStrand(&self) -> HtsResult<bool> {
        self.getPrimaryInterval().map(|x| x.forwardStrand).ok_or_else(|| Failure(
            3, "java.lang.UnsupportedOperationException: no forward or backward strand if unmapped".into()
        ))
    }

    // Static Mapping.toString(read) preserves the raw SA suffix. In contrast,
    // Mapping.fromRead reorders supplementary alignments after the primary.
    pub fn toStringForRead(read: &SAMRecord) -> HtsResult<String> {
        if !mapped(read) || read.getCigar().map_err(invalid)?.getPaddedReferenceLength() == 0 {
            return Ok(UNMAPPED_STR.to_owned());
        }
        let mut out = AlignmentInterval::fromRead(read)?.toSATagString();
        if let Some(tag) = read.getStringAttribute(SAMTag::SA).map_err(invalid)? {
            out.push(';');
            out.push_str(tag);
            if out.ends_with(';') {
                out.pop();
            }
        }
        Ok(out)
    }
}

impl fmt::Display for Mapping {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if !self.isMapped() {
            return f.write_str(UNMAPPED_STR);
        }
        for (i, interval) in self.intervals.iter().enumerate() {
            if i != 0 {
                f.write_str(HEADER_FIELD_LIST_SEPARATOR_STR)?;
            }
            write!(f, "{interval}")?;
        }
        Ok(())
    }
}

pub struct FastqRead {
    header: String,
    bases: Vec<u8>,
    quals: Vec<u8>,
}

impl FastqRead {
    pub fn new(read: &SAMRecord, includeMappingLocation: bool) -> HtsResult<Self> {
        let header = Self::composeHeaderLine(read, includeMappingLocation)?;
        let mut bases = read.getReadBases().unwrap_or_default().to_vec();
        let mut quals = read.getBaseQualities().unwrap_or_default().to_vec();
        if mapped(read) && read.getReadNegativeStrandFlag() {
            SequenceUtil::reverseComplementInPlace(&mut bases);
            SequenceUtil::reverseQualities(&mut quals);
        }
        Ok(Self { header, bases, quals })
    }

    fn composeHeaderLine(read: &SAMRecord, includeMappingLocation: bool) -> HtsResult<String> {
        let suffix = TemplateFragmentOrdinal::forRead(read).nameSuffix();
        let mut header = format!("@{}{suffix}", read.getReadName().unwrap_or("null"));
        if includeMappingLocation {
            header.push(HEADER_FIELD_SEPARATOR_CHR);
            header.push_str(MAPPING_FIELD_EQUAL_TO);
            header.push_str(&Mapping::toStringForRead(read)?);
        }
        Ok(header)
    }

    pub fn getHeader(&self) -> &str { &self.header }
    pub fn getId(&self) -> &str {
        self.header[1..].split(HEADER_FIELD_SEPARATOR_CHR).next().unwrap_or_default()
    }
    pub fn getName(&self) -> &str {
        let id = self.getId();
        id.rsplit_once(FRAGMENT_NUMBER_SEPARATOR_CHR).map_or(id, |(name, _)| name)
    }
    pub fn getDescription(&self) -> &str {
        self.header.split_once(HEADER_FIELD_SEPARATOR_CHR).map_or("", |(_, desc)| desc)
    }
    pub fn getMapping(&self) -> HtsResult<Option<Mapping>> {
        self.header.split_once(MAPPING_FIELD_EQUAL_TO).map(|(_, value)| {
            let text = value.split(HEADER_FIELD_SEPARATOR_CHR).next().unwrap_or_default();
            Mapping::fromString(text)
        }).transpose()
    }
    pub fn getBases(&self) -> &[u8] { &self.bases }
    pub fn getQuals(&self) -> &[u8] { &self.quals }
}

pub fn readToFastqSeqId(read: &SAMRecord, includeMappingLocation: bool) -> HtsResult<String> {
    let suffix = TemplateFragmentOrdinal::forRead(read).nameSuffix();
    let mut id = format!("{}{suffix}\t", read.getReadName().unwrap_or("null"));
    if includeMappingLocation {
        // The original constructs a Mapping first to validate the SA tag.
        Mapping::fromRead(read)?;
        id.push(HEADER_FIELD_SEPARATOR_CHR);
        id.push_str(&Mapping::toStringForRead(read)?);
    }
    Ok(id)
}

pub fn readFastqStream(reader: impl BufRead, fileName: &str) -> HtsResult<Vec<FastqRead>> {
    let mut records = Vec::with_capacity(10_000);
    let mut lines = reader.lines();
    let mut lineNo = 0;
    while let Some(header) = lines.next().transpose().map_err(error)? {
        lineNo += 1;
        if !header.starts_with('@') || header[1..].split('\t').next().unwrap_or_default().is_empty() {
            return Err(error(format!("In FASTQ file {fileName} sequence identifier line does not start with @ on line {lineNo}")));
        }
        let calls = lines.next().transpose().map_err(error)?.ok_or_else(||
            error(format!("In FASTQ file {fileName} file truncated: missing calls.")))?;
        let separator = lines.next().transpose().map_err(error)?.ok_or_else(||
            error(format!("In FASTQ file {fileName} file truncated: missing + line.")))?;
        lineNo += 2;
        if !separator.starts_with('+') {
            return Err(error(format!("In FASTQ file {fileName} separator line does not start with + on line {lineNo}")));
        }
        lineNo += 1;
        let quality = lines.next().transpose().map_err(error)?.ok_or_else(||
            Failure(2, format!("Bad input: In FASTQ file {fileName} file truncated: missing quals.")))?;
        let (nc, nq) = (calls.encode_utf16().count(), quality.encode_utf16().count());
        if nc != nq {
            return Err(Failure(2, format!(
                "Bad input: In FASTQ file {fileName} there are {nq} quality scores on line {lineNo} but there are {nc} base calls."
            )));
        }
        let mut quals = quality.into_bytes();
        SAMUtils::fastqToPhredInPlace(&mut quals).map_err(invalid)?;
        records.push(FastqRead { header, bases: calls.into_bytes(), quals });
    }
    Ok(records)
}

pub fn writeFastqStream<'a>(
    writer: &mut impl Write, reads: impl IntoIterator<Item = &'a FastqRead>,
) -> HtsResult<()> {
    let mut encoded = Vec::new();
    for read in reads {
        if read.header.contains(' ') {
            return Err(Failure(3, format!("java.lang.IllegalStateException: Blank found: {}", read.header)));
        }
        writer.write_all(read.header.as_bytes()).map_err(error)?;
        writer.write_all(b"\n").map_err(error)?;
        writer.write_all(&read.bases).map_err(error)?;
        writer.write_all(b"\n+\n").map_err(error)?;
        encoded.clear();
        for &q in &read.quals {
            encoded.push(SAMUtils::phredToFastqScore(i32::from(q as i8)).map_err(invalid)? as u8);
        }
        writer.write_all(&encoded).map_err(error)?;
        writer.write_all(b"\n").map_err(error)?;
    }
    Ok(())
}

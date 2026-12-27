//! Structural variation evidence and its tab-delimited Spark representation.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    sv_interval::SVInterval,
    sv_read_metadata::ReadMetadata,
    template_fragment_ordinal::TemplateFragmentOrdinal,
    text_md_codec::{parseMDString, MDElement},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTag, TextCigarCodec};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

pub(crate) enum ReadKind {
    SplitRead,
    LargeIndel,
    MateUnmapped,
    InterContigPair,
    OutiesPair,
    SameStrandPair,
    WeirdTemplateSize,
}
impl ReadKind {
    fn name(&self) -> &'static str {
        match self {
            Self::SplitRead => "SplitRead",
            Self::LargeIndel => "LargeIndel",
            Self::MateUnmapped => "MateUnmapped",
            Self::InterContigPair => "InterContigPair",
            Self::OutiesPair => "OutiesPair",
            Self::SameStrandPair => "SameStrandPair",
            Self::WeirdTemplateSize => "WeirdTemplateSize",
        }
    }
}
pub(crate) struct ReadEvidence<'a> {
    read: &'a SAMRecord,
    name: &'a str,
    cigar: &'a str,
    kind: ReadKind,
    forwardStrand: bool,
    location: SVInterval,
    distalTarget: Option<(SVInterval, bool)>,
}
pub(crate) enum BreakpointEvidence<'a> {
    TemplateSizeAnomaly {
        location: SVInterval,
        readCount: i32,
    },
    Read(ReadEvidence<'a>),
}

/// Fields consulted by the density and clustering stages. A qualifying
/// split read has exactly one SA alignment. Other mapped evidence has at
/// most one distal mate, and aggregate evidence never has a target.
#[derive(Clone, Copy, Debug)]
pub struct Evidence {
    location: SVInterval,
    weight: i32,
    validated: bool,
    target: Option<crate::paired_stranded_intervals::PairedStrandedIntervals>,
}
impl Evidence {
    pub fn new(location: SVInterval, weight: i32, validated: bool) -> Self {
        Self {location, weight, validated, target: None}
    }
    pub fn withTarget(mut self, upstream: bool, target: crate::stranded_interval::StrandedInterval) -> Self {
        self.target = Some(crate::paired_stranded_intervals::PairedStrandedIntervals::new(
            crate::stranded_interval::StrandedInterval::new(self.location, upstream), target,
        ));
        self
    }
    pub fn getLocation(self) -> SVInterval { self.location }
    pub fn getWeight(self) -> i32 { self.weight }
    pub fn isValidated(self) -> bool { self.validated }
    pub fn setValidated(&mut self, validated: bool) { self.validated = validated; }
    pub fn target(self) -> Option<crate::paired_stranded_intervals::PairedStrandedIntervals> {
        self.target
    }
}

impl From<&BreakpointEvidence<'_>> for Evidence {
    fn from(evidence: &BreakpointEvidence<'_>) -> Self {
        match evidence {
            BreakpointEvidence::TemplateSizeAnomaly {location, ..} => Self::new(*location, 5, false),
            BreakpointEvidence::Read(read) => {
                let item = Self::new(read.location, 1, false);
                if let Some((loc, strand)) = read.distalTarget {
                    item.withTarget(read.forwardStrand, crate::stranded_interval::StrandedInterval::new(loc, strand))
                } else {
                    item
                }
            }
        }
    }
}

impl<'a> From<BreakpointEvidence<'a>> for crate::find_breakpoint_evidence_spark::ClassifiedEvidence<'a> {
    fn from(item: BreakpointEvidence<'a>) -> Self {
        let evidence = Evidence::from(&item);
        let (template,splitRead) = match item {
            BreakpointEvidence::Read(read) if read.distalTarget.is_some() => {
                (Some(read.name), matches!(read.kind, ReadKind::SplitRead))
            }
            _ => (None,false),
        };
        Self { evidence, template, splitRead }
    }
}

fn gatk(message: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"),
    )
}
pub(crate) fn fixedWidthInterval(contig: i32, locus: i32, uncertainty: i32) -> HtsResult<SVInterval> {
    SVInterval::new(
        contig,
        locus.wrapping_sub(uncertainty).max(1),
        locus.wrapping_add(uncertainty),
    )
}
fn getLeadingMismatches(read: &SAMRecord, fromStart: bool) -> HtsResult<i32> {
    let Some(raw) = read.getStringAttribute(SAMTag::MD).map_err(user)? else {
        return Ok(0);
    };
    let elements = parseMDString(raw)?;
    let mut count = 0;
    for idx in 0..elements.len() {
        let element = &elements[if fromStart {
            idx
        } else {
            elements.len() - 1 - idx
        }];
        if matches!(element,MDElement::Match(len) if *len>0) {
            break;
        }
        count += element.getLength();
    }
    Ok(count)
}
fn restOfFragmentInterval(
    read: &SAMRecord,
    contig: i32,
    templateLen: i32,
) -> HtsResult<SVInterval> {
    if read.getReadNegativeStrandFlag() {
        let readStart = read
            .getAlignmentStart()
            .wrapping_add(getLeadingMismatches(read, true)?);
        let start = read
            .getUnclippedEnd()
            .map_err(user)?
            .wrapping_add(1)
            .wrapping_sub(templateLen);
        SVInterval::new(contig, start.max(1), readStart)
    } else {
        let readEnd = read
            .getAlignmentEnd()
            .map_err(user)?
            .wrapping_add(1)
            .wrapping_sub(getLeadingMismatches(read, false)?);
        let end = read
            .getUnclippedStart()
            .map_err(user)?
            .wrapping_add(templateLen);
        SVInterval::new(contig, readEnd, end)
    }
}
fn getMateTargetInterval(
    read: &SAMRecord,
    metadata: &ReadMetadata,
    templateLen: i32,
) -> HtsResult<(SVInterval, bool)> {
    let contig = metadata.getContigID(read.getMateReferenceName())?;
    let pos = read.getMateAlignmentStart();
    let reverse = read.getFlags() & 32 != 0;
    let length = match read.getStringAttribute(SAMTag::MC).map_err(user)? {
        Some(raw) => TextCigarCodec::decode(raw)
            .map_err(user)?
            .getPaddedReferenceLength(),
        None => read.getReadLength(),
    };
    let (start, end) = if reverse {
        (
            pos.wrapping_sub(templateLen).wrapping_add(length),
            pos.wrapping_add(2),
        )
    } else {
        (
            pos.wrapping_add(length).wrapping_sub(2),
            pos.wrapping_add(templateLen),
        )
    };
    Ok((SVInterval::new(contig, start.max(0), end)?, !reverse))
}
struct SAMapping<'a> {
    contig: &'a str,
    pos: i32,
    forward: bool,
    cigar: &'a str,
    mapQ: i32,
}
fn parseSATag(raw: &str) -> HtsResult<Vec<SAMapping<'_>>> {
    let parse = |v: &str| {
        parseInt(&JStr::from(v)).map_err(|_| {
            Failure(
                3,
                format!("java.lang.NumberFormatException: For input string: \"{v}\""),
            )
        })
    };
    let mut mappings = Vec::new();
    for text in raw.trim_end_matches(';').split(';') {
        let mut fields = text.split(',');
        let mut field = || {
            fields
                .next()
                .ok_or_else(|| gatk(format!("Could not parse SATag: {text}")))
        };
        let contig = field()?;
        let pos = parse(field()?)?;
        let forward = field()? == "+";
        let cigar = field()?;
        let mapQ = parse(field()?)?;
        let _mismatches = parse(field()?)?;
        if fields.next().is_some() {
            return Err(gatk(format!("Could not parse SATag: {text}")));
        }
        mappings.push(SAMapping {
            contig,
            pos,
            forward,
            cigar,
            mapQ,
        });
    }
    Ok(mappings)
}
fn getDistalTargets(
    read: &SAMRecord,
    metadata: &ReadMetadata,
    location: SVInterval,
    rightClipped: bool,
    minMapQ: i32,
) -> HtsResult<Option<(SVInterval, bool)>> {
    let Some(raw) = read.getStringAttribute(SAMTag::SA).map_err(user)? else {
        return Ok(None);
    };
    let mappings = parseSATag(raw)?;
    let [mapping] = mappings.as_slice() else {
        return Ok(None);
    };
    let rightOnRead = (!read.getReadNegativeStrandFlag()) == rightClipped;
    let strand = if rightOnRead {
        !mapping.forward
    } else {
        mapping.forward
    };
    let contig = metadata.getContigID(mapping.contig)?;
    let cigar = TextCigarCodec::decode(mapping.cigar).map_err(user)?;
    let pos = if strand {
        mapping.pos.wrapping_add(cigar.getPaddedReferenceLength())
    } else {
        mapping.pos
    };
    let target = SVInterval::new(contig, pos.wrapping_sub(3).max(1), pos.wrapping_add(4))?;
    let allowed = contig == location.contig
        || (!metadata.crossContigsToIgnore.contains(&contig)
            && !metadata.crossContigsToIgnore.contains(&location.contig));
    Ok(
        (mapping.mapQ >= minMapQ && allowed && !target.overlaps(location))
            .then_some((target, strand)),
    )
}
impl<'a> BreakpointEvidence<'a> {
    fn readEvidence(
        read: &'a SAMRecord,
        kind: ReadKind,
        location: SVInterval,
        forwardStrand: bool,
        distalTarget: Option<(SVInterval, bool)>,
    ) -> HtsResult<Self> {
        let name = read
            .getReadName()
            .ok_or_else(|| gatk("Read has no name."))?;
        let cigar = read
            .tryGetCigarString()
            .map_err(user)?
            .filter(|s| !s.is_empty())
            .ok_or_else(|| gatk("Read has no cigar string."))?;
        Ok(Self::Read(ReadEvidence {
            read,
            name,
            cigar,
            kind,
            location,
            forwardStrand,
            distalTarget,
        }))
    }
    pub(crate) fn splitRead(
        read: &'a SAMRecord,
        metadata: &ReadMetadata,
        contig: i32,
        clippedAtStart: bool,
        minMapQ: i32,
    ) -> HtsResult<Self> {
        let pos = if clippedAtStart {
            read.getAlignmentStart()
        } else {
            read.getAlignmentEnd().map_err(user)?
        };
        let location = fixedWidthInterval(contig, pos, 3)?;
        let target = getDistalTargets(read, metadata, location, !clippedAtStart, minMapQ)?;
        Self::readEvidence(read, ReadKind::SplitRead, location, !clippedAtStart, target)
    }
    pub(crate) fn largeIndel(read: &'a SAMRecord, contig: i32, pos: i32) -> HtsResult<Self> {
        Self::readEvidence(
            read,
            ReadKind::LargeIndel,
            fixedWidthInterval(contig, pos, 4)?,
            true,
            None,
        )
    }
    pub(crate) fn discordantPair(
        read: &'a SAMRecord,
        metadata: &ReadMetadata,
        contig: i32,
        kind: ReadKind,
        templateLen: i32,
        minMapQ: i32,
    ) -> HtsResult<Self> {
        let location = restOfFragmentInterval(read, contig, templateLen)?;
        let target = if matches!(kind, ReadKind::MateUnmapped) {
            None
        } else {
            let (interval, forward) = getMateTargetInterval(read, metadata, templateLen)?;
            let quality = read
                .getIntegerAttribute(SAMTag::MQ)
                .map_err(user)?
                .unwrap_or(i32::MAX);
            (location.isUpstreamOf(interval)
                && quality >= minMapQ
                && !interval.overlaps(location)
                && !metadata.crossContigsToIgnore.contains(&interval.contig))
            .then_some((interval, forward))
        };
        Self::readEvidence(
            read,
            kind,
            location,
            !read.getReadNegativeStrandFlag(),
            target,
        )
    }
    pub(crate) fn stringRep(&self) -> String {
        match self {
            Self::TemplateSizeAnomaly {
                location,
                readCount,
            } => format!("{location}\t5\tTemplateSizeAnomaly\t\t{readCount}"),
            Self::Read(e) => {
                let suffix = TemplateFragmentOrdinal::forRead(e.read).nameSuffix();
                let target = e
                    .distalTarget
                    .map_or_else(String::new, |(interval, strand)| {
                        format!("{interval}{}", u8::from(strand))
                    });
                format!(
                    "{}\t1\t{}\t{target}\t{}{suffix}\t{}\t{}\t{}\t{}",
                    e.location,
                    e.kind.name(),
                    e.name,
                    u8::from(e.forwardStrand),
                    e.read.getInferredInsertSize(),
                    e.cigar,
                    e.read.getMappingQuality()
                )
            }
        }
    }
}

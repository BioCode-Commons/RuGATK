//! Primary-chromosome segmentation and ordered jumps from an assembly alignment.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    sv_aligned_assembly::{fixed, javaLength, readCount, readInt, requiredString},
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval,
    sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments,
    sv_read_metadata::KryoOutput,
    sv_simple_chimera::SimpleChimera,
    sv_strand_switch::StrandSwitch,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_jdk::java::lang::object::JavaHash;
use std::{
    collections::HashSet,
    io::{self, Read, Write},
};

pub(crate) fn interval(chr: &str, start: i32, end: i32) -> HtsResult<SimpleInterval> {
    SimpleInterval::new(Some(chr), start, end).map_err(|e| Failure(3, e.to_string()))
}

fn point(span: &SimpleInterval, start: bool) -> HtsResult<SimpleInterval> {
    let pos = if start {
        span.getStart()
    } else {
        span.getEnd()
    };
    interval(span.getContig(), pos, pos)
}

pub(crate) fn writeInterval<W: Write>(
    out: &mut KryoOutput<W>,
    span: &SimpleInterval,
) -> io::Result<()> {
    out.writeString(Some(span.getContig()))?;
    out.writeInt(span.getStart())?;
    out.writeInt(span.getEnd())
}

pub(crate) fn readInterval(input: &mut impl Read) -> HtsResult<SimpleInterval> {
    interval(&requiredString(input)?, readInt(input)?, readInt(input)?)
}

pub(crate) fn combine(h: i32, n: i32) -> i32 {
    h.wrapping_mul(31).wrapping_add(n)
}

fn invalid(s: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {s}"))
}

#[derive(Debug, PartialEq, Eq)]
pub struct BasicInfo {
    pub eventPrimaryChromosome: String,
    pub forwardStrandRep: bool,
    pub alpha: SimpleInterval,
    pub omega: SimpleInterval,
}

impl BasicInfo {
    pub fn new(contig: &AlignedContig) -> HtsResult<Self> {
        if contig.isUnmapped() {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Trying to extract information from unmapped read: {}",contig.toString())));
        }
        let head = contig.getHeadAlignment()?;
        let tail = contig.getTailAlignment()?;
        let (left, right) = if head.forwardStrand {
            (head, tail)
        } else {
            (tail, head)
        };
        Ok(Self {
            eventPrimaryChromosome: head.referenceSpan.getContig().to_owned(),
            forwardStrandRep: head.forwardStrand,
            alpha: point(&left.referenceSpan, true)?,
            omega: point(&right.referenceSpan, false)?,
        })
    }

    pub fn getRefRegionBoundedByAlphaAndOmega(&self) -> HtsResult<SimpleInterval> {
        interval(
            &self.eventPrimaryChromosome,
            self.alpha.getStart(),
            self.omega.getEnd(),
        )
    }

    pub fn toString(&self) -> String {
        format!(
            "primary chr: {}\tstrand rep:{}\talpha: {}\tomega: {}",
            self.eventPrimaryChromosome,
            if self.forwardStrandRep { '+' } else { '-' },
            self.alpha,
            self.omega
        )
    }

    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }
    pub fn hashCode(&self) -> i32 {
        [
            i32::from(self.forwardStrandRep),
            self.alpha.hashCode(),
            self.omega.hashCode(),
        ]
        .into_iter()
        .fold(self.eventPrimaryChromosome.java_hash(), combine)
    }
    fn serialize<W: Write>(&self, out: &mut KryoOutput<W>) -> io::Result<()> {
        out.writeString(Some(&self.eventPrimaryChromosome))?;
        out.writeBytes(&[u8::from(self.forwardStrandRep)])?;
        writeInterval(out, &self.alpha)?;
        writeInterval(out, &self.omega)
    }
    fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        Ok(Self {
            eventPrimaryChromosome: requiredString(input)?,
            forwardStrandRep: fixed::<1>(input)?[0] == 1,
            alpha: readInterval(input)?,
            omega: readInterval(input)?,
        })
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct Jump {
    pub start: SimpleInterval,
    pub landing: SimpleInterval,
    pub strandSwitch: StrandSwitch,
    pub gapSize: i32,
}

impl Jump {
    pub fn new(one: &AlignmentInterval, two: &AlignmentInterval) -> HtsResult<Self> {
        if AlignmentInterval::overlapOnContig(one, two) > 0 {
            return Err(invalid(
                "assumption that input alignments DO NOT overlap is violated.",
            ));
        }
        let strandSwitch = SimpleChimera::determineStrandSwitch(one, two);
        // Leave the first block at its 3' end and enter the next at its 5' end.
        let (startAtLeft, landAtLeft) = match strandSwitch {
            StrandSwitch::NO_SWITCH => (!one.forwardStrand, one.forwardStrand),
            StrandSwitch::FORWARD_TO_REVERSE => (false, false),
            StrandSwitch::REVERSE_TO_FORWARD => (true, true),
        };
        Ok(Self {
            start: point(&one.referenceSpan, startAtLeft)?,
            landing: point(&two.referenceSpan, landAtLeft)?,
            strandSwitch,
            gapSize: two
                .startInAssembledContig
                .wrapping_sub(one.endInAssembledContig)
                .wrapping_sub(1)
                .max(0),
        })
    }
    pub fn isGapped(&self) -> bool {
        self.gapSize > 0
    }
    pub fn toString(&self) -> String {
        format!(
            "Jump start: {}\tjump landing: {}\t{:?}\t{}",
            self.start,
            self.landing,
            self.strandSwitch,
            if self.isGapped() { 'G' } else { 'C' }
        )
    }
    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }
    pub fn hashCode(&self) -> i32 {
        [
            self.landing.hashCode(),
            self.strandSwitch as i32,
            self.gapSize,
        ]
        .into_iter()
        .fold(self.start.hashCode(), combine)
    }
    fn serialize<W: Write>(&self, out: &mut KryoOutput<W>) -> io::Result<()> {
        writeInterval(out, &self.start)?;
        writeInterval(out, &self.landing)?;
        out.writeInt(self.strandSwitch as i32)?;
        out.writeInt(self.gapSize)
    }
    fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let start = readInterval(input)?;
        let landing = readInterval(input)?;
        let strandSwitch=match readInt(input)?{
            0=>StrandSwitch::NO_SWITCH,1=>StrandSwitch::FORWARD_TO_REVERSE,2=>StrandSwitch::REVERSE_TO_FORWARD,
            i=>return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length 3"))),
        };
        Ok(Self {
            start,
            landing,
            strandSwitch,
            gapSize: readInt(input)?,
        })
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct CpxVariantInducingAssemblyContig {
    contigWithFineTunedAlignments: AssemblyContigWithFineTunedAlignments,
    basicInfo: BasicInfo,
    jumps: Vec<Jump>,
    eventPrimaryChromosomeSegmentingLocations: Vec<SimpleInterval>,
}

impl CpxVariantInducingAssemblyContig {
    pub fn new(
        contigWithFineTunedAlignments: AssemblyContigWithFineTunedAlignments,
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let context = |basic: Option<&BasicInfo>, jumps: Option<&[Jump]>| {
            Failure(
                3,
                format!(
                    "org.broadinstitute.hellbender.exceptions.GATKException: {}",
                    Self::describe(&contigWithFineTunedAlignments, basic, jumps, None)
                ),
            )
        };
        let basicInfo = BasicInfo::new(contigWithFineTunedAlignments.getSourceContig())
            .map_err(|_| context(None, None))?;
        let jumps = Self::extractJumpsOnReference(contigWithFineTunedAlignments.getAlignments())
            .map_err(|_| context(Some(&basicInfo), None))?;
        let eventPrimaryChromosomeSegmentingLocations =
            Self::extractSegmentingRefLocationsOnEventPrimaryChromosome(
                &jumps, &basicInfo, dictionary,
            )
            .map_err(|_| context(Some(&basicInfo), Some(&jumps)))?;
        Ok(Self {
            contigWithFineTunedAlignments,
            basicInfo,
            jumps,
            eventPrimaryChromosomeSegmentingLocations,
        })
    }

    pub fn extractJumpsOnReference(alignments: &[AlignmentInterval]) -> HtsResult<Vec<Jump>> {
        if alignments.is_empty() {
            return Err(invalid("Illegal Capacity: -1"));
        }
        alignments
            .windows(2)
            .map(|pair| Jump::new(&pair[0], &pair[1]))
            .collect()
    }

    pub fn extractSegmentingRefLocationsOnEventPrimaryChromosome(
        jumps: &[Jump],
        basicInfo: &BasicInfo,
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Vec<SimpleInterval>> {
        let region = basicInfo.getRefRegionBoundedByAlphaAndOmega()?;
        let mut points: Vec<_> = jumps
            .iter()
            .flat_map(|j| [&j.start, &j.landing])
            .filter(|p| !Self::alignmentIsDisjointFromAlphaOmega(p, &region))
            .collect();
        // All surviving points lie on the same chromosome. A singleton
        // stream never invokes the Java comparator or reads the dictionary.
        if points.len() > 1 && dictionary.getSequenceIndex(region.getContig()) < 0 {
            return Err(invalid(
                "Can't do comparison because Locatables' contigs not found in sequence dictionary",
            ));
        }
        points.sort_unstable_by_key(|p| (p.getStart(), p.getEnd()));
        points.dedup();
        Ok(points.into_iter().cloned().collect())
    }

    pub fn alignmentIsDisjointFromAlphaOmega(
        span: &SimpleInterval,
        region: &SimpleInterval,
    ) -> bool {
        !span.overlaps(Some(region))
    }

    pub fn getPreprocessedTig(&self) -> &AssemblyContigWithFineTunedAlignments {
        &self.contigWithFineTunedAlignments
    }
    pub fn getBasicInfo(&self) -> &BasicInfo {
        &self.basicInfo
    }
    pub fn getJumps(&self) -> &[Jump] {
        &self.jumps
    }
    pub fn getEventPrimaryChromosomeSegmentingLocations(&self) -> &[SimpleInterval] {
        &self.eventPrimaryChromosomeSegmentingLocations
    }
    pub fn getTwoBaseBoundaries(&self) -> HtsResult<HashSet<SimpleInterval>> {
        let region = self.basicInfo.getRefRegionBoundedByAlphaAndOmega()?;
        let alignments = self.contigWithFineTunedAlignments.getAlignments();
        let mut result = HashSet::with_capacity(2 * alignments.len());
        for aln in alignments {
            let span = &aln.referenceSpan;
            if region.contains(Some(span)) {
                result.insert(interval(
                    region.getContig(),
                    span.getStart(),
                    span.getStart().wrapping_add(1),
                )?);
                result.insert(interval(
                    region.getContig(),
                    span.getEnd().wrapping_sub(1),
                    span.getEnd(),
                )?);
            }
        }
        Ok(result)
    }

    fn describe(
        contig: &AssemblyContigWithFineTunedAlignments,
        basic: Option<&BasicInfo>,
        jumps: Option<&[Jump]>,
        locations: Option<&[SimpleInterval]>,
    ) -> String {
        let info = basic.map_or_else(|| "null".into(), BasicInfo::toString);
        let jumps = jumps.map_or_else(
            || "null".into(),
            |js| {
                format!(
                    "[{}]",
                    js.iter().map(Jump::toString).collect::<Vec<_>>().join(", ")
                )
            },
        );
        let loc = locations.map_or_else(
            || "null".into(),
            |points| {
                format!(
                    "[{}]",
                    points
                        .iter()
                        .map(ToString::to_string)
                        .collect::<Vec<_>>()
                        .join(", ")
                )
            },
        );
        format!("CpxVariantInducingAssemblyContig{{contigWithFineTunedAlignments={}, basicInfo={info}, jumps={jumps}, eventPrimaryChromosomeSegmentingLocations={loc}}}",contig.toString())
    }
    pub fn toString(&self) -> String {
        Self::describe(
            self.getPreprocessedTig(),
            Some(self.getBasicInfo()),
            Some(self.getJumps()),
            Some(self.getEventPrimaryChromosomeSegmentingLocations()),
        )
    }
    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }
    pub fn hashCode(&self) -> i32 {
        self.hashCodeWithOperatorHashes(&crate::sv_aligned_contig::DEFAULT_OPERATOR_HASHES)
    }
    pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> i32 {
        let h = self
            .contigWithFineTunedAlignments
            .hashCodeWithOperatorHashes(hashes);
        let jump = self.jumps.iter().map(Jump::hashCode).fold(1, combine);
        let points = self
            .eventPrimaryChromosomeSegmentingLocations
            .iter()
            .map(SimpleInterval::hashCode)
            .fold(1, combine);
        [self.basicInfo.hashCode(), jump, points]
            .into_iter()
            .fold(h, combine)
    }
    pub fn serialize(&self, writer: &mut impl Write) -> io::Result<()> {
        let mut out = KryoOutput::new(writer);
        self.contigWithFineTunedAlignments.serialize(&mut out)?;
        self.basicInfo.serialize(&mut out)?;
        out.writeInt(javaLength(self.jumps.len())?)?;
        for jump in &self.jumps {
            jump.serialize(&mut out)?;
        }
        out.writeInt(javaLength(
            self.eventPrimaryChromosomeSegmentingLocations.len(),
        )?)?;
        for point in &self.eventPrimaryChromosomeSegmentingLocations {
            writeInterval(&mut out, point)?;
        }
        out.flush()
    }
    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let contigWithFineTunedAlignments =
            AssemblyContigWithFineTunedAlignments::deserialize(input)?;
        let basicInfo = BasicInfo::deserialize(input)?;
        let n = readCount(input)?;
        let mut jumps = Vec::with_capacity(n.min(128));
        for _ in 0..n {
            jumps.push(Jump::deserialize(input)?);
        }
        let n = readInt(input)?;
        let mut eventPrimaryChromosomeSegmentingLocations =
            Vec::with_capacity(n.clamp(0, 256) as usize);
        for _ in 0..n {
            eventPrimaryChromosomeSegmentingLocations.push(readInterval(input)?);
        }
        Ok(Self {
            contigWithFineTunedAlignments,
            basicInfo,
            jumps,
            eventPrimaryChromosomeSegmentingLocations,
        })
    }
}

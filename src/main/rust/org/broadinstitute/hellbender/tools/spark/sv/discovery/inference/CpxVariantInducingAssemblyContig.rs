//! Disjoint assembly alignments and the reference breakpoints of a complex event.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval as Interval,
    sv_aligned_assembly::{fixed, javaLength, readCount, readInt, requiredString},
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval as Aln,
    sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments as Tig,
    sv_read_metadata::KryoOutput,
    sv_simple_chimera::SimpleChimera,
    sv_strand_switch::StrandSwitch,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::{
    collections::HashSet,
    fmt,
    io::{self, Read, Write},
};

pub(crate) fn interval(chr: &str, start: i32, end: i32) -> HtsResult<Interval> {
    Interval::new(Some(chr), start, end).map_err(|e| Failure(3, e.to_string()))
}
fn point(span: &Interval, atEnd: bool) -> HtsResult<Interval> {
    let pos = if atEnd {
        span.getEnd()
    } else {
        span.getStart()
    };
    interval(span.getContig(), pos, pos)
}
pub(crate) fn readLoc(input: &mut impl Read) -> HtsResult<Interval> {
    interval(&requiredString(input)?, readInt(input)?, readInt(input)?)
}
pub(crate) fn writeLoc<W: Write>(out: &mut KryoOutput<W>, loc: &Interval) -> io::Result<()> {
    out.writeString(Some(loc.getContig()))?;
    out.writeInt(loc.getStart())?;
    out.writeInt(loc.getEnd())
}
pub(crate) fn writeLocs<W: Write>(out: &mut KryoOutput<W>, all: &[Interval]) -> io::Result<()> {
    out.writeInt(javaLength(all.len())?)?;
    for loc in all {
        writeLoc(out, loc)?;
    }
    Ok(())
}
pub(crate) fn readLocs(input: &mut impl Read) -> HtsResult<Vec<Interval>> {
    let mut result = Vec::new();
    for _ in 0..readCount(input)? {
        result.push(readLoc(input)?);
    }
    Ok(result)
}
pub(crate) fn combine(a: i32, b: i32) -> i32 {
    a.wrapping_mul(31).wrapping_add(b)
}
pub(crate) fn stringHash(s: &str) -> i32 {
    rupicard_jdk::java::lang::j_str::JStr::from(s).hashCode()
}
pub(crate) fn intervalHash(s: &[Interval]) -> i32 {
    s.iter().map(Interval::hashCode).fold(1, combine)
}
pub(crate) fn list<T: fmt::Display>(s: &[T]) -> String {
    format!(
        "[{}]",
        s.iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ")
    )
}

#[derive(Debug, PartialEq, Eq)]
pub struct BasicInfo {
    pub eventPrimaryChromosome: String,
    pub forwardStrandRep: bool,
    pub alpha: Interval,
    pub omega: Interval,
}
impl BasicInfo {
    pub fn new(contig: &AlignedContig) -> HtsResult<Self> {
        let alignments = contig.getAlignments();
        let Some(head) = alignments.first() else {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Trying to extract information from unmapped read: ({}, [])",contig.getContigName())));
        };
        let tail = &alignments[alignments.len() - 1];
        let (first, last) = if head.forwardStrand {
            (head, tail)
        } else {
            (tail, head)
        };
        Ok(Self {
            eventPrimaryChromosome: head.referenceSpan.getContig().into(),
            forwardStrandRep: head.forwardStrand,
            alpha: point(&first.referenceSpan, false)?,
            omega: point(&last.referenceSpan, true)?,
        })
    }
    pub fn getRefRegionBoundedByAlphaAndOmega(&self) -> HtsResult<Interval> {
        interval(
            &self.eventPrimaryChromosome,
            self.alpha.getStart(),
            self.omega.getEnd(),
        )
    }
    fn write<W: Write>(&self, out: &mut KryoOutput<W>) -> io::Result<()> {
        out.writeString(Some(&self.eventPrimaryChromosome))?;
        out.writeBytes(&[self.forwardStrandRep as u8])?;
        writeLoc(out, &self.alpha)?;
        writeLoc(out, &self.omega)
    }
    pub fn serialize(&self, w: &mut impl Write) -> io::Result<()> {
        let mut out = KryoOutput::new(w);
        self.write(&mut out)?;
        out.flush()
    }
    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        Ok(Self {
            eventPrimaryChromosome: requiredString(input)?,
            forwardStrandRep: fixed::<1>(input)?[0] == 1,
            alpha: readLoc(input)?,
            omega: readLoc(input)?,
        })
    }
    pub fn hashCode(&self) -> i32 {
        [
            self.forwardStrandRep as i32,
            self.alpha.hashCode(),
            self.omega.hashCode(),
        ]
        .into_iter()
        .fold(stringHash(&self.eventPrimaryChromosome), combine)
    }
}
impl fmt::Display for BasicInfo {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "primary chr: {}\tstrand rep:{}\talpha: {}\tomega: {}",
            self.eventPrimaryChromosome,
            if self.forwardStrandRep { '+' } else { '-' },
            self.alpha,
            self.omega
        )
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct Jump {
    pub start: Interval,
    pub landing: Interval,
    pub strandSwitch: StrandSwitch,
    pub gapSize: i32,
}
impl Jump {
    pub fn new(one: &Aln, two: &Aln) -> HtsResult<Self> {
        if Aln::overlapOnContig(one, two) > 0 {
            return Err(Failure(3,"java.lang.IllegalArgumentException: assumption that input alignments DO NOT overlap is violated.".into()));
        }
        // Departure uses the outgoing end, landing uses the incoming end.
        Ok(Self {
            start: point(&one.referenceSpan, one.forwardStrand)?,
            landing: point(&two.referenceSpan, !two.forwardStrand)?,
            strandSwitch: SimpleChimera::determineStrandSwitch(one, two),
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
    fn write<W: Write>(&self, out: &mut KryoOutput<W>) -> io::Result<()> {
        writeLoc(out, &self.start)?;
        writeLoc(out, &self.landing)?;
        out.writeInt(self.strandSwitch as i32)?;
        out.writeInt(self.gapSize)
    }
    pub fn serialize(&self, w: &mut impl Write) -> io::Result<()> {
        let mut out = KryoOutput::new(w);
        self.write(&mut out)?;
        out.flush()
    }
    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        use StrandSwitch::*;
        let start = readLoc(input)?;
        let landing = readLoc(input)?;
        let strandSwitch=match readInt(input)?{
   0=>NO_SWITCH,1=>FORWARD_TO_REVERSE,2=>REVERSE_TO_FORWARD,
   n=>return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {n} out of bounds for length 3")))
  };
        Ok(Self {
            start,
            landing,
            strandSwitch,
            gapSize: readInt(input)?,
        })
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
}
impl fmt::Display for Jump {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "Jump start: {}\tjump landing: {}\t{:?}\t{}",
            self.start,
            self.landing,
            self.strandSwitch,
            if self.isGapped() { "G" } else { "C" }
        )
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct CpxVariantInducingAssemblyContig {
    contig: Tig,
    basicInfo: BasicInfo,
    jumps: Vec<Jump>,
    locations: Vec<Interval>,
}
impl CpxVariantInducingAssemblyContig {
    pub fn new(contig: Tig, dictionary: &SAMSequenceDictionary) -> HtsResult<Self> {
        let mut basic = None;
        let mut jumps = None;
        let result = (|| {
            let info = BasicInfo::new(contig.getSourceContig())?;
            let info = basic.insert(info);
            let values = jumps.insert(Self::extractJumpsOnReference(contig.getAlignments())?);
            Self::extractSegmentingRefLocationsOnEventPrimaryChromosome(values, info, dictionary)
        })();
        match (basic, jumps, result) {
            (Some(basicInfo), Some(jumps), Ok(locations)) => Ok(Self {
                contig,
                basicInfo,
                jumps,
                locations,
            }),
            (basic, jumps, Err(cause)) => {
                let b = basic
                    .map(|v| v.to_string())
                    .unwrap_or_else(|| "null".to_owned());
                let j = jumps
                    .as_deref()
                    .map(list)
                    .unwrap_or_else(|| "null".to_owned());
                Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: CpxVariantInducingAssemblyContig{{contigWithFineTunedAlignments={contig}, basicInfo={b}, jumps={j}, eventPrimaryChromosomeSegmentingLocations=null}}\nCaused by: {}",cause.1)))
            }
            _ => Err(Failure(3, "Missing complex event geometry".into())),
        }
    }
    pub fn extractJumpsOnReference(alignments: &[Aln]) -> HtsResult<Vec<Jump>> {
        if alignments.is_empty() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Illegal Capacity: -1".into(),
            ));
        }
        alignments
            .windows(2)
            .map(|pair| Jump::new(&pair[0], &pair[1]))
            .collect()
    }
    pub fn alignmentIsDisjointFromAlphaOmega(alignment: &Interval, region: &Interval) -> bool {
        !alignment.overlaps(Some(region))
    }
    pub fn extractSegmentingRefLocationsOnEventPrimaryChromosome(
        jumps: &[Jump],
        info: &BasicInfo,
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Vec<Interval>> {
        let region = info.getRefRegionBoundedByAlphaAndOmega()?;
        let mut locations: Vec<_> = jumps
            .iter()
            .flat_map(|j| [&j.start, &j.landing])
            .filter(|loc| !Self::alignmentIsDisjointFromAlphaOmega(loc, &region))
            .cloned()
            .collect();
        // The overlap filter leaves a single chromosome. The comparator still
        // checks that chromosome in the dictionary when comparing two entries.
        if locations.len() > 1 && dictionary.getSequenceIndex(region.getContig()) < 0 {
            return Err(Failure(3,"java.lang.IllegalArgumentException: Can't do comparison because Locatables' contigs not found in sequence dictionary".into()));
        }
        locations.sort_by_key(|loc| (loc.getStart(), loc.getEnd()));
        locations.dedup();
        Ok(locations)
    }
    pub fn getPreprocessedTig(&self) -> &Tig {
        &self.contig
    }
    pub fn getBasicInfo(&self) -> &BasicInfo {
        &self.basicInfo
    }
    pub fn getJumps(&self) -> &[Jump] {
        &self.jumps
    }
    pub fn getEventPrimaryChromosomeSegmentingLocations(&self) -> &[Interval] {
        &self.locations
    }
    pub fn getTwoBaseBoundaries(&self) -> HtsResult<HashSet<Interval>> {
        let region = self.basicInfo.getRefRegionBoundedByAlphaAndOmega()?;
        let mut boundaries = HashSet::new();
        for a in self.contig.getAlignments() {
            let s = &a.referenceSpan;
            if !region.contains(Some(s)) {
                continue;
            }
            boundaries.insert(interval(
                region.getContig(),
                s.getStart(),
                s.getStart().wrapping_add(1),
            )?);
            boundaries.insert(interval(
                region.getContig(),
                s.getEnd().wrapping_sub(1),
                s.getEnd(),
            )?);
        }
        Ok(boundaries)
    }
    pub fn serialize(&self, w: &mut impl Write) -> io::Result<()> {
        let mut out = KryoOutput::new(w);
        self.contig.serialize(&mut out)?;
        self.basicInfo.write(&mut out)?;
        out.writeInt(javaLength(self.jumps.len())?)?;
        for jump in &self.jumps {
            jump.write(&mut out)?;
        }
        writeLocs(&mut out, &self.locations)?;
        out.flush()
    }
    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let contig = Tig::deserialize(input)?;
        let basicInfo = BasicInfo::deserialize(input)?;
        let mut jumps = Vec::new();
        for _ in 0..readCount(input)? {
            jumps.push(Jump::deserialize(input)?);
        }
        Ok(Self {
            contig,
            basicInfo,
            jumps,
            locations: readLocs(input)?,
        })
    }
    pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> i32 {
        let jumps = self.jumps.iter().map(Jump::hashCode).fold(1, combine);
        [
            self.basicInfo.hashCode(),
            jumps,
            intervalHash(&self.locations),
        ]
        .into_iter()
        .fold(self.contig.hashCodeWithOperatorHashes(hashes), combine)
    }
    pub fn hashCode(&self) -> i32 {
        self.hashCodeWithOperatorHashes(&[0, 1, 2, 3, 4, 5, 6, 7, 8])
    }
}
impl fmt::Display for CpxVariantInducingAssemblyContig {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f,"CpxVariantInducingAssemblyContig{{contigWithFineTunedAlignments={}, basicInfo={}, jumps={}, eventPrimaryChromosomeSegmentingLocations={}}}",self.contig,self.basicInfo,list(&self.jumps),list(&self.locations))
    }
}

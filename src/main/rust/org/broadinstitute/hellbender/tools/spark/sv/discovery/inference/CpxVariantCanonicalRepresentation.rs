//! Reference segmentation, alternate arrangements and supporting sequence for complex SVs.
#![allow(non_snake_case)]
use crate::{
    cpx_inducing_contig::{
        combine, interval, intervalHash, list, readLoc, readLocs, stringHash, writeLoc, writeLocs,
        BasicInfo, CpxVariantInducingAssemblyContig as Event, Jump,
    },
    cpx_variant_type::CpxVariantType,
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{CPX_EVENT_ALT_ARRANGEMENTS, CPX_SV_REF_SEGMENTS, SEQ_ALT_HAPLOTYPE},
    simple_interval::SimpleInterval as Interval,
    sv_aligned_assembly::{javaLength, readCount, readInt, requiredString, underflow},
    sv_alignment_interval::AlignmentInterval as Aln,
    sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments as Tig,
    sv_read_metadata::KryoOutput,
};
use ruhtsjdk::htsjdk::{
    samtools::util::SequenceUtil, variant::variantcontext::VariantContextBuilder,
};
use std::{
    collections::{BTreeMap, HashSet},
    fmt,
    io::{self, Read, Write},
};
pub const UNMAPPED_INSERTION: &str = "UINS";
pub(crate) fn unhandled(text: impl fmt::Display) -> Failure {
    Failure(3,format!("org.broadinstitute.hellbender.tools.spark.sv.discovery.inference.CpxVariantInterpreter$UnhandledCaseSeen: {text}"))
}
fn absent() -> Failure {
    Failure(
        3,
        "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
    )
}
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct CpxVariantCanonicalRepresentation {
    affectedRefRegion: Interval,
    referenceSegments: Vec<Interval>,
    eventDescriptions: Vec<String>,
    altSeq: Vec<u8>,
}
impl CpxVariantCanonicalRepresentation {
    pub fn new(event: &Event) -> HtsResult<Self> {
        let info = event.getBasicInfo();
        let tig = event.getPreprocessedTig();
        let locs = event.getEventPrimaryChromosomeSegmentingLocations();
        if locs.len() == 1 {
            Self::checkBoundedBySharedSingleBase(event)?;
        }
        let boundaries = event.getTwoBaseBoundaries()?;
        let region = Self::getAffectedReferenceRegion(locs)?;
        let segments = Self::extractRefSegments(info, locs, &boundaries)?;
        let descriptions =
            Self::extractAltArrangements(info, tig.getAlignments(), event.getJumps(), &segments)?;
        let alt = Self::extractAltHaplotypeSeq(tig, &segments, info)?;
        Ok(Self {
            affectedRefRegion: region,
            referenceSegments: segments,
            eventDescriptions: descriptions,
            altSeq: alt,
        })
    }
    fn checkBoundedBySharedSingleBase(event: &Event) -> HtsResult<()> {
        if event
            .getEventPrimaryChromosomeSegmentingLocations()
            .first()
            .ok_or_else(absent)?
            .size()
            != 1
        {
            return Err(unhandled(format!("run into unseen case where only one reference segmenting location is found but its size is not 1:\n{event}")));
        }
        let alignments = event.getPreprocessedTig().getAlignments();
        let region = event.getBasicInfo().getRefRegionBoundedByAlphaAndOmega()?;
        if alignments.len() < 2 {
            return Err(absent());
        }
        if alignments[1..alignments.len() - 1]
            .iter()
            .any(|a| a.referenceSpan.overlaps(Some(&region)))
        {
            return Err(unhandled(format!("run into unseen case where only one reference segmenting location is found but some middle alignments are overlapping alpha-omega region:\t{region}\n{event}")));
        }
        Ok(())
    }
    pub fn getAffectedReferenceRegion(locs: &[Interval]) -> HtsResult<Interval> {
        let first = locs.first().ok_or_else(absent)?;
        interval(
            first.getContig(),
            first.getStart(),
            locs[locs.len() - 1].getEnd(),
        )
    }
    pub fn extractRefSegments(
        info: &BasicInfo,
        locs: &[Interval],
        bounds: &HashSet<Interval>,
    ) -> HtsResult<Vec<Interval>> {
        if locs.is_empty() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Illegal Capacity: -1".into(),
            ));
        }
        if locs.len() == 1 {
            return Ok(locs.to_vec());
        }
        let mut result = Vec::new();
        for pair in locs.windows(2) {
            let (left, right) = (pair[0].getEnd(), pair[1].getStart());
            if right <= left {
                continue;
            }
            let segment = interval(&info.eventPrimaryChromosome, left, right)?;
            if right - left > 1 || bounds.contains(&segment) {
                result.push(segment);
            }
        }
        Ok(result)
    }
    pub fn extractAltArrangements(
        info: &BasicInfo,
        alignments: &[Aln],
        jumps: &[Jump],
        segments: &[Interval],
    ) -> HtsResult<Vec<String>> {
        if jumps.is_empty() {
            return Err(Failure(3, "java.util.NoSuchElementException".into()));
        }
        if jumps.len() + 1 != alignments.len() {
            return Err(Failure(3, "Inconsistent alignment and jump counts".into()));
        }
        if segments.len() == 1 && segments[0].size() == 1 {
            return Ok(Self::descriptionsForSingleSharedBaseByHeadTail(
                info, alignments, jumps,
            ));
        }
        let region = info.getRefRegionBoundedByAlphaAndOmega()?;
        let mut result = Vec::new();
        let mut insertions = Vec::new();
        let forward = info.forwardStrandRep;
        for i in 0..alignments.len() {
            let a = &alignments[if forward { i } else { alignments.len() - 1 - i }];
            let step = i.min(jumps.len() - 1);
            let jump = &jumps[if forward {
                step
            } else {
                jumps.len() - 1 - step
            }];
            let disjoint = Event::alignmentIsDisjointFromAlphaOmega(&a.referenceSpan, &region);
            let same = forward == a.forwardStrand;
            if disjoint {
                // The original stores a signed insertion index. Index zero always
                // follows its non-positive branch, including a co-oriented insertion.
                let index = result.len();
                let sign = if same && index > 0 { "" } else { "-" };
                insertions.push((index, format!("{sign}{}", a.referenceSpan)));
            } else {
                for offset in 0..segments.len() {
                    let j = if same {
                        offset
                    } else {
                        segments.len() - 1 - offset
                    };
                    if a.referenceSpan.contains(Some(&segments[j])) {
                        result.push(format!("{}{}", if same { "" } else { "-" }, j + 1));
                    }
                }
            }
            if jump.isGapped() && (disjoint || i < jumps.len()) {
                result.push(format!("{UNMAPPED_INSERTION}-{}", jump.gapSize));
            }
        }
        for (index, description) in insertions.into_iter().rev() {
            result.insert(index, description);
        }
        Ok(result)
    }
    fn descriptionsForSingleSharedBaseByHeadTail(
        info: &BasicInfo,
        alignments: &[Aln],
        jumps: &[Jump],
    ) -> Vec<String> {
        let mut result = vec!["1".into()];
        for (i, jump) in jumps.iter().enumerate() {
            if i > 0 {
                let a = &alignments[i];
                let sign = if info.forwardStrandRep == a.forwardStrand {
                    ""
                } else {
                    "-"
                };
                result.push(format!("{sign}{}", a.referenceSpan));
            }
            if jump.isGapped() {
                result.push(format!("{UNMAPPED_INSERTION}-{}", jump.gapSize));
            }
        }
        result.push("1".into());
        result
    }

    pub fn extractAltHaplotypeSeq(
        tig: &Tig,
        segments: &[Interval],
        info: &BasicInfo,
    ) -> HtsResult<Vec<u8>> {
        let head = tig.getHeadAlignment()?;
        let tail = tig.getTailAlignment()?;
        let forward = info.forwardStrandRep;
        let mut from = head.endInAssembledContig;
        let mut to = tail.startInAssembledContig;
        if let (Some(a), Some(b)) = (segments.first(), segments.last()) {
            let (first, last) = if forward { (a, b) } else { (b, a) };
            let x = &head.referenceSpan;
            let y = &tail.referenceSpan;
            if first.overlaps(Some(x)) {
                let overlap = first
                    .intersect(Some(x))
                    .map_err(|e| Failure(3, e.to_string()))?;
                if overlap.size() > 1 {
                    from = head.readIntervalAlignedToRefSpan(&overlap)?.0;
                }
            } else {
                let adjacent = if forward {
                    first.getStart() - x.getEnd() == 1
                } else {
                    x.getStart() - first.getEnd() == 1
                };
                if !adjacent {
                    return Err(unhandled(format!("1st segment is not overlapping with head alignment but it is not immediately before/after the head alignment either\n{tig}\nSegments:\t{}",list(segments))));
                }
            }
            if last.overlaps(Some(y)) {
                let overlap = last
                    .intersect(Some(y))
                    .map_err(|e| Failure(3, e.to_string()))?;
                if overlap.size() > 1 {
                    to = tail.readIntervalAlignedToRefSpan(&overlap)?.1;
                }
            } else {
                let adjacent = if forward {
                    y.getStart() - last.getEnd() == 1
                } else {
                    last.getStart() - y.getEnd() == 1
                };
                if !adjacent {
                    return Err(unhandled(tig));
                }
            }
        }
        let bases = tig.getContigSequence();
        let start = from.wrapping_sub(1);
        if to < start {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: {start} > {to}"),
            ));
        }
        if start < 0 || start as usize > bases.len() {
            return Err(Failure(
                3,
                format!(
                    "java.lang.ArrayIndexOutOfBoundsException: invalid source position {start}"
                ),
            ));
        }
        let mut result = bases[start as usize..(to as usize).min(bases.len())].to_vec();
        // Arrays.copyOfRange pads the suffix when the requested end exceeds the array.
        result.resize((to - start) as usize, 0);
        if !forward {
            SequenceUtil::reverseComplementInPlace(&mut result);
        }
        Ok(result)
    }
    pub fn toVariantContext(&self, refBases: &[u8]) -> HtsResult<VariantContextBuilder> {
        let mut attrs = BTreeMap::new();
        attrs.insert(
            CPX_EVENT_ALT_ARRANGEMENTS.into(),
            self.eventDescriptions.join(",").into(),
        );
        if !self.referenceSegments.is_empty() {
            attrs.insert(
                CPX_SV_REF_SEGMENTS.into(),
                self.referenceSegments
                    .iter()
                    .map(Interval::toString)
                    .collect::<Vec<_>>()
                    .join(",")
                    .into(),
            );
        }
        let variant = CpxVariantType::new(
            &self.affectedRefRegion,
            refBases,
            self.altSeq.len() as i32,
            attrs,
        )
        .map_err(|e| Failure(3, format!("{}: {}", e.className(), e)))?;
        let mut builder = variant.getBasicInformation();
        builder.attribute(
            SEQ_ALT_HAPLOTYPE,
            String::from_utf8_lossy(&self.altSeq).into_owned(),
        );
        Ok(builder)
    }
    pub fn getAffectedRefRegion(&self) -> &Interval {
        &self.affectedRefRegion
    }
    pub fn getReferenceSegments(&self) -> &[Interval] {
        &self.referenceSegments
    }
    pub fn getEventDescriptions(&self) -> &[String] {
        &self.eventDescriptions
    }
    pub fn getAltSeq(&self) -> &[u8] {
        &self.altSeq
    }
    pub fn serialize(&self, w: &mut impl Write) -> io::Result<()> {
        let mut out = KryoOutput::new(w);
        writeLoc(&mut out, &self.affectedRefRegion)?;
        writeLocs(&mut out, &self.referenceSegments)?;
        out.writeInt(javaLength(self.eventDescriptions.len())?)?;
        for s in &self.eventDescriptions {
            out.writeString(Some(s))?;
        }
        out.writeInt(javaLength(self.altSeq.len())?)?;
        out.writeBytes(&self.altSeq)?;
        out.flush()
    }
    pub fn deserialize(r: &mut impl Read) -> HtsResult<Self> {
        let affectedRefRegion = readLoc(r)?;
        let referenceSegments = readLocs(r)?;
        let mut eventDescriptions = Vec::new();
        for _ in 0..readCount(r)? {
            eventDescriptions.push(requiredString(r)?);
        }
        let count = readInt(r)?;
        if count < 0 {
            return Err(Failure(
                3,
                format!("java.lang.NegativeArraySizeException: {count}"),
            ));
        }
        let mut altSeq = Vec::new();
        r.take(count as u64)
            .read_to_end(&mut altSeq)
            .map_err(|e| Failure(3, e.to_string()))?;
        if altSeq.len() != count as usize {
            return Err(underflow());
        }
        Ok(Self {
            affectedRefRegion,
            referenceSegments,
            eventDescriptions,
            altSeq,
        })
    }
    pub fn hashCode(&self) -> i32 {
        let descriptions = self
            .eventDescriptions
            .iter()
            .map(|s| stringHash(s))
            .fold(1, combine);
        let bases = self
            .altSeq
            .iter()
            .map(|b| (*b as i8) as i32)
            .fold(1, combine);
        [self.affectedRefRegion.hashCode(), descriptions, bases]
            .into_iter()
            .fold(intervalHash(&self.referenceSegments), combine)
    }
}
impl fmt::Display for CpxVariantCanonicalRepresentation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let bases = self.altSeq.iter().map(|&b| b as i8).collect::<Vec<_>>();
        write!(f,"CpxVariantCanonicalRepresentation{{affectedRefRegion={}, referenceSegments={}, eventDescriptions={}, altSeq={bases:?}}}",self.affectedRefRegion,list(&self.referenceSegments),list(&self.eventDescriptions))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        sv_aligned_contig::AlignedContig, sv_fine_tuned_alignments::AlignmentSignatureBasicType,
    };
    use ruhtsjdk::htsjdk::samtools::{SAMSequenceDictionary, SAMSequenceRecord};
    const BASES: &[u8] = b"AAAAAAAAACGGTTTTAACCGAAAAAAAAA";
    fn event(tags: &[&str]) -> HtsResult<Event> {
        let mut dict = SAMSequenceDictionary::new();
        for c in ["chr1", "chr2"] {
            dict.addSequence(SAMSequenceRecord::new(c, 5000).unwrap())
                .unwrap();
        }
        let alns = tags
            .iter()
            .map(|s| Aln::fromSATag(s))
            .collect::<HtsResult<Vec<_>>>()?;
        let contig = AlignedContig::new("test".into(), BASES.to_vec(), Some(alns))?;
        Event::new(Tig::new(contig), &dict)
    }
    const FORWARD: [&str; 3] = [
        "chr1,100,+,10M20S,60,0,10",
        "chr2,300,+,10S10M10S,60,0,10",
        "chr1,110,+,20S10M,60,0,10",
    ];
    #[test]
    fn mapped_insertion_at_index_zero_retains_the_original_sign() {
        let e = event(&FORWARD).unwrap();
        assert_eq!(
            e.getPreprocessedTig().getAlignmentSignatureBasicType(),
            AlignmentSignatureBasicType::COMPLEX
        );
        assert_eq!(e.getJumps().len(), 2);
        assert_eq!(e.getTwoBaseBoundaries().unwrap().len(), 4);
        let c = CpxVariantCanonicalRepresentation::new(&e).unwrap();
        assert!(c.getReferenceSegments().is_empty());
        assert_eq!(c.getEventDescriptions(), ["-chr2:300-309"]);
        assert_eq!(c.getAltSeq(), &BASES[9..21]);
        let builder = c.toVariantContext(b"A").unwrap();
        assert_eq!(builder.getStart(), 109);
        assert_eq!(builder.getStop(), 110);
        let attrs = builder.getAttributes().unwrap();
        assert!(attrs.contains_key(CPX_EVENT_ALT_ARRANGEMENTS));
        assert!(!attrs.contains_key(CPX_SV_REF_SEGMENTS));
        assert!(attrs.contains_key(SEQ_ALT_HAPLOTYPE));
    }
    #[test]
    fn reverse_representation_complements_the_inclusive_range() {
        let e = event(&[
            "chr1,110,-,20S10M,60,0,10",
            "chr2,300,+,10S10M10S,60,0,10",
            "chr1,100,-,10M20S,60,0,10",
        ])
        .unwrap();
        let c = CpxVariantCanonicalRepresentation::new(&e).unwrap();
        assert_eq!(c.getAffectedRefRegion().to_string(), "chr1:109-110");
        assert_eq!(c.getAltSeq(), b"CGGTTAAAACCG");
    }
    #[test]
    fn shared_base_and_roundtrips() {
        let e = event(&[FORWARD[0], FORWARD[1], "chr1,109,+,20S10M,60,0,10"]).unwrap();
        let c = CpxVariantCanonicalRepresentation::new(&e).unwrap();
        assert_eq!(c.getEventDescriptions(), ["1", "chr2:300-309", "1"]);
        assert_eq!(
            c.getReferenceSegments(),
            [interval("chr1", 109, 109).unwrap()]
        );
        let mut bytes = Vec::new();
        e.serialize(&mut bytes).unwrap();
        assert_eq!(Event::deserialize(&mut bytes.as_slice()).unwrap(), e);
        bytes.pop();
        assert!(Event::deserialize(&mut bytes.as_slice()).is_err());
        bytes.clear();
        c.serialize(&mut bytes).unwrap();
        assert_eq!(
            CpxVariantCanonicalRepresentation::deserialize(&mut bytes.as_slice()).unwrap(),
            c
        );
        bytes.pop();
        assert!(CpxVariantCanonicalRepresentation::deserialize(&mut bytes.as_slice()).is_err());
    }
    #[test]
    fn overlapping_query_alignments_retain_the_failure_cause() {
        let err = event(&[FORWARD[0], "chr2,300,+,9S10M11S,60,0,10", FORWARD[2]]).unwrap_err();
        assert!(err.1.contains("Caused by: java.lang.IllegalArgumentException: assumption that input alignments DO NOT overlap is violated."));
    }
}

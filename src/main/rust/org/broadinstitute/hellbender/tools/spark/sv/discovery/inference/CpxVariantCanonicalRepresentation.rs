//! Affected reference interval, ordered segments, alternate arrangement and sequence.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{CPX_EVENT_ALT_ARRANGEMENTS, CPX_SV_REF_SEGMENTS, SEQ_ALT_HAPLOTYPE},
    simple_interval::SimpleInterval,
    sv_aligned_assembly::{javaLength, readCount, readInt, requiredString},
    sv_alignment_interval::AlignmentInterval,
    sv_cpx_variant_inducing_assembly_contig::{
        combine, interval, readInterval, writeInterval, BasicInfo,
        CpxVariantInducingAssemblyContig as Evidence, Jump,
    },
    sv_cpx_variant_interpreter::unhandledCaseSeen,
    sv_cpx_variant_type::CpxVariantType,
    sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments,
    sv_read_metadata::KryoOutput,
};
use ruhtsjdk::htsjdk::{
    samtools::util::SequenceUtil,
    variant::variantcontext::{VariantAttribute, VariantContextBuilder},
};
use rupicard_jdk::java::lang::object::JavaHash;
use std::{
    collections::HashSet,
    io::{self, Read, Write},
};

pub const UNMAPPED_INSERTION: &str = "UINS";

#[derive(Debug, PartialEq, Eq, Hash)]
pub struct CpxVariantCanonicalRepresentation {
    affectedRefRegion: SimpleInterval,
    referenceSegments: Vec<SimpleInterval>,
    eventDescriptions: Vec<String>,
    altSeq: Vec<u8>,
}

fn empty() -> Failure {
    Failure(
        3,
        "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
    )
}
fn describe(segments: &[SimpleInterval], delimiter: &str) -> String {
    segments
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(delimiter)
}

impl CpxVariantCanonicalRepresentation {
    fn checkBoundedBySharedSingleBase(evidence: &Evidence) -> HtsResult<()> {
        if evidence
            .getEventPrimaryChromosomeSegmentingLocations()
            .first()
            .ok_or_else(empty)?
            .size()
            != 1
        {
            return Err(unhandledCaseSeen(format!("run into unseen case where only one reference segmenting location is found but its size is not 1:\n{}",evidence.toString())));
        }
        let alignments = evidence.getPreprocessedTig().getAlignments();
        let region = evidence
            .getBasicInfo()
            .getRefRegionBoundedByAlphaAndOmega()?;
        if alignments.len() < 2 {
            return Err(Failure(
                3,
                format!(
                    "java.lang.IllegalArgumentException: fromIndex(1) > toIndex({})",
                    alignments.len() as i32 - 1
                ),
            ));
        }
        if alignments[1..alignments.len() - 1]
            .iter()
            .any(|x| !Evidence::alignmentIsDisjointFromAlphaOmega(&x.referenceSpan, &region))
        {
            return Err(unhandledCaseSeen(format!("run into unseen case where only one reference segmenting location is found but some middle alignments are overlapping alpha-omega region:\t{region}\n{}",evidence.toString())));
        }
        Ok(())
    }
    pub fn new(evidence: &Evidence) -> HtsResult<Self> {
        let info = evidence.getBasicInfo();
        let tig = evidence.getPreprocessedTig();
        let points = evidence.getEventPrimaryChromosomeSegmentingLocations();
        if points.len() == 1 {
            Self::checkBoundedBySharedSingleBase(evidence)?;
        }
        let boundaries = evidence.getTwoBaseBoundaries()?;
        let affectedRefRegion = Self::getAffectedReferenceRegion(points)?;
        let referenceSegments = Self::extractRefSegments(info, points, &boundaries)?;
        let eventDescriptions = Self::extractAltArrangements(
            info,
            tig.getAlignments(),
            evidence.getJumps(),
            &referenceSegments,
        )?;
        let altSeq = Self::extractAltHaplotypeSeq(tig, &referenceSegments, info)?;
        Ok(Self {
            affectedRefRegion,
            referenceSegments,
            eventDescriptions,
            altSeq,
        })
    }
    pub fn getAffectedReferenceRegion(points: &[SimpleInterval]) -> HtsResult<SimpleInterval> {
        let first = points.first().ok_or_else(empty)?;
        interval(
            first.getContig(),
            first.getStart(),
            points[points.len() - 1].getEnd(),
        )
    }
    pub fn extractRefSegments(
        info: &BasicInfo,
        points: &[SimpleInterval],
        twoBaseBoundaries: &HashSet<SimpleInterval>,
    ) -> HtsResult<Vec<SimpleInterval>> {
        if points.len() == 1 {
            return Ok(points.to_vec());
        }
        if points.is_empty() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Illegal Capacity: -1".into(),
            ));
        }
        let mut segments = Vec::with_capacity(points.len() - 1);
        for pair in points.windows(2) {
            let (left, right) = (pair[0].getEnd(), pair[1].getStart());
            if right > left {
                let segment = interval(&info.eventPrimaryChromosome, left, right)?;
                if right - left > 1 || twoBaseBoundaries.contains(&segment) {
                    segments.push(segment);
                }
            }
        }
        Ok(segments)
    }
    pub fn extractAltArrangements(
        info: &BasicInfo,
        alignments: &[AlignmentInterval],
        jumps: &[Jump],
        segments: &[SimpleInterval],
    ) -> HtsResult<Vec<String>> {
        if segments.len() == 1 && segments[0].size() == 1 {
            return Self::descriptionsForSingleSharedBaseByHeadTail(info, alignments, jumps);
        }
        if jumps.is_empty() {
            return Err(Failure(3, "java.util.NoSuchElementException".into()));
        }
        let region = info.getRefRegionBoundedByAlphaAndOmega()?;
        let forward = info.forwardStrandRep;
        let mut descriptions = Vec::with_capacity(2 * segments.len());
        // Java records signed insertion indices before adding disjoint labels.
        // Appending in traversal order avoids later middle insertions. At index
        // zero both signs become zero, which the Java branch renders as '-'.
        let mut labels = 0;
        for i in 0..alignments.len() {
            let aln = &alignments[if forward { i } else { alignments.len() - 1 - i }];
            let k = i.min(jumps.len() - 1);
            let gap = jumps[if forward { k } else { jumps.len() - 1 - k }].gapSize;
            let same = forward == aln.forwardStrand;
            let disjoint = Evidence::alignmentIsDisjointFromAlphaOmega(&aln.referenceSpan, &region);
            if disjoint {
                let sign = if same && descriptions.len() > labels {
                    ""
                } else {
                    "-"
                };
                descriptions.push(format!("{sign}{}", aln.referenceSpan));
                labels += 1;
            } else {
                for j in 0..segments.len() {
                    let m = if same { j } else { segments.len() - 1 - j };
                    if aln.referenceSpan.contains(Some(&segments[m])) {
                        let n = m as i32 + 1;
                        descriptions.push((if same { n } else { -n }).to_string());
                    }
                }
            }
            // Java retains the last gap after consuming the iterator, and
            // only suppresses that gap for a non-disjoint terminal alignment.
            if gap > 0 && (disjoint || i < jumps.len()) {
                descriptions.push(format!("{UNMAPPED_INSERTION}-{gap}"));
            }
        }
        Ok(descriptions)
    }
    fn descriptionsForSingleSharedBaseByHeadTail(
        info: &BasicInfo,
        alignments: &[AlignmentInterval],
        jumps: &[Jump],
    ) -> HtsResult<Vec<String>> {
        let mut descriptions = vec!["1".to_owned()];
        let first = jumps.first().ok_or_else(empty)?;
        if first.isGapped() {
            descriptions.push(format!("{UNMAPPED_INSERTION}-{}", first.gapSize));
        }
        for (i, aln) in alignments
            .iter()
            .enumerate()
            .take(alignments.len().saturating_sub(1))
            .skip(1)
        {
            let sign = if info.forwardStrandRep == aln.forwardStrand {
                ""
            } else {
                "-"
            };
            descriptions.push(format!("{sign}{}", aln.referenceSpan));
            let jump=jumps.get(i).ok_or_else(||Failure(3,format!("java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}",jumps.len())))?;
            if jump.isGapped() {
                descriptions.push(format!("{UNMAPPED_INSERTION}-{}", jump.gapSize));
            }
        }
        descriptions.push("1".to_owned());
        Ok(descriptions)
    }

    pub fn extractAltHaplotypeSeq(
        tig: &AssemblyContigWithFineTunedAlignments,
        segments: &[SimpleInterval],
        info: &BasicInfo,
    ) -> HtsResult<Vec<u8>> {
        let head = tig.getHeadAlignment()?;
        let tail = tig.getTailAlignment()?;
        let mut start = head.endInAssembledContig;
        let mut end = tail.startInAssembledContig;
        if let (Some(left), Some(right)) = (segments.first(), segments.last()) {
            let (first, last) = if info.forwardStrandRep {
                (left, right)
            } else {
                (right, left)
            };
            let a = &head.referenceSpan;
            let b = &tail.referenceSpan;
            if first.overlaps(Some(a)) {
                let span = first
                    .intersect(Some(a))
                    .map_err(|e| Failure(3, e.to_string()))?;
                if span.size() != 1 {
                    start = head.readIntervalAlignedToRefSpan(&span)?.0;
                }
            } else {
                let gap = if info.forwardStrandRep {
                    first.getStart() - a.getEnd()
                } else {
                    a.getStart() - first.getEnd()
                };
                if gap != 1 {
                    return Err(unhandledCaseSeen(format!("1st segment is not overlapping with head alignment but it is not immediately before/after the head alignment either\n{}\nSegments:\t[{}]",tig.toString(),describe(segments,", "))));
                }
            }
            if last.overlaps(Some(b)) {
                let span = last
                    .intersect(Some(b))
                    .map_err(|e| Failure(3, e.to_string()))?;
                if span.size() != 1 {
                    end = tail.readIntervalAlignedToRefSpan(&span)?.1;
                }
            } else {
                let gap = if info.forwardStrandRep {
                    b.getStart() - last.getEnd()
                } else {
                    last.getStart() - b.getEnd()
                };
                if gap != 1 {
                    return Err(unhandledCaseSeen(tig.toString()));
                }
            }
        }
        let bases = tig.getContigSequence();
        let from = start.wrapping_sub(1);
        if from > end {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: {from} > {end}"),
            ));
        }
        if from < 0 {
            return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: arraycopy: source index {from} out of bounds for byte[{}]",bases.len())));
        }
        if from as usize > bases.len() {
            return Err(Failure(
                3,
                format!(
                    "java.lang.ArrayIndexOutOfBoundsException: arraycopy: length {} is negative",
                    bases.len() as i64 - i64::from(from)
                ),
            ));
        }
        // Arrays.copyOfRange uses an exclusive endpoint and pads past the end.
        let mut seq = bases[from as usize..(end as usize).min(bases.len())].to_vec();
        seq.resize((end - from) as usize, 0);
        if !info.forwardStrandRep {
            SequenceUtil::reverseComplementInPlace(&mut seq);
        }
        Ok(seq)
    }

    pub fn toVariantContext(&self, refBases: &[u8]) -> HtsResult<VariantContextBuilder> {
        let mut attrs = vec![(
            CPX_EVENT_ALT_ARRANGEMENTS,
            VariantAttribute::String(self.eventDescriptions.join(",")),
        )];
        if !self.referenceSegments.is_empty() {
            attrs.push((
                CPX_SV_REF_SEGMENTS,
                VariantAttribute::String(describe(&self.referenceSegments, ",")),
            ));
        }
        let mut builder = CpxVariantType::new(
            &self.affectedRefRegion,
            refBases,
            self.altSeq.len() as i32,
            attrs,
        )?
        .getBasicInformation();
        builder.attribute(
            SEQ_ALT_HAPLOTYPE,
            String::from_utf8_lossy(&self.altSeq).into_owned(),
        );
        Ok(builder)
    }
    pub fn getAffectedRefRegion(&self) -> &SimpleInterval {
        &self.affectedRefRegion
    }
    pub fn getReferenceSegments(&self) -> &[SimpleInterval] {
        &self.referenceSegments
    }
    pub fn getEventDescriptions(&self) -> &[String] {
        &self.eventDescriptions
    }
    pub fn getAltSeq(&self) -> &[u8] {
        &self.altSeq
    }
    pub fn toString(&self) -> String {
        let seq = self
            .altSeq
            .iter()
            .map(|&x| (x as i8).to_string())
            .collect::<Vec<_>>()
            .join(", ");
        format!("CpxVariantCanonicalRepresentation{{affectedRefRegion={}, referenceSegments=[{}], eventDescriptions=[{}], altSeq=[{}]}}",self.affectedRefRegion,describe(&self.referenceSegments,", "),self.eventDescriptions.join(", "),seq)
    }
    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }
    pub fn hashCode(&self) -> i32 {
        let segments = self
            .referenceSegments
            .iter()
            .map(SimpleInterval::hashCode)
            .fold(1, combine);
        let descriptions = self
            .eventDescriptions
            .iter()
            .map(|s| s.java_hash())
            .fold(1, combine);
        let seq = self
            .altSeq
            .iter()
            .map(|&x| i32::from(x as i8))
            .fold(1, combine);
        [self.affectedRefRegion.hashCode(), descriptions, seq]
            .into_iter()
            .fold(segments, combine)
    }
    pub fn serialize(&self, writer: &mut impl Write) -> io::Result<()> {
        let mut out = KryoOutput::new(writer);
        writeInterval(&mut out, &self.affectedRefRegion)?;
        out.writeInt(javaLength(self.referenceSegments.len())?)?;
        for segment in &self.referenceSegments {
            writeInterval(&mut out, segment)?;
        }
        out.writeInt(javaLength(self.eventDescriptions.len())?)?;
        for description in &self.eventDescriptions {
            out.writeString(Some(description))?;
        }
        out.writeInt(javaLength(self.altSeq.len())?)?;
        out.writeBytes(&self.altSeq)?;
        out.flush()
    }
    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let affectedRefRegion = readInterval(input)?;
        let count = readCount(input)?;
        let mut referenceSegments = Vec::with_capacity(count.min(128));
        for _ in 0..count {
            referenceSegments.push(readInterval(input)?);
        }
        let count = readCount(input)?;
        let mut eventDescriptions = Vec::with_capacity(count.min(128));
        for _ in 0..count {
            eventDescriptions.push(requiredString(input)?);
        }
        let n = readInt(input)?;
        if n < 0 {
            return Err(Failure(
                3,
                format!("java.lang.NegativeArraySizeException: {n}"),
            ));
        }
        let mut altSeq = Vec::with_capacity((n as usize).min(8192));
        input
            .take(n as u64)
            .read_to_end(&mut altSeq)
            .map_err(|e| Failure(3, e.to_string()))?;
        // Kryo Input.read(byte[]) may return fewer bytes; new byte[n] supplies zeroes.
        altSeq.resize(n as usize, 0);
        Ok(Self {
            affectedRefRegion,
            referenceSegments,
            eventDescriptions,
            altSeq,
        })
    }
}

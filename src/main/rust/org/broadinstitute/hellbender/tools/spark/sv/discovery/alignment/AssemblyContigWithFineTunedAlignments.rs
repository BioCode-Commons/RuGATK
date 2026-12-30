//! The two-alignment containment and reference-order predicate.
#![allow(non_snake_case)]
use crate::sv_alignment_interval::AlignmentInterval;

pub const NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME: &str = "NONE";

pub fn hasIncompletePictureFromTwoAlignments(
    headAlignment: &AlignmentInterval,
    tailAlignment: &AlignmentInterval,
) -> bool {
    let one = &headAlignment.referenceSpan;
    let two = &tailAlignment.referenceSpan;
    if one.getContig() != two.getContig() {
        return false;
    }
    if one.contains(Some(two)) || two.contains(Some(one)) {
        return true;
    }
    if headAlignment.forwardStrand != tailAlignment.forwardStrand {
        one.overlaps(Some(two))
    } else if headAlignment.forwardStrand {
        one.getStart() > two.getStart() && one.getStart() <= two.getEnd()
    } else {
        two.getStart() > one.getStart() && two.getStart() <= one.getEnd()
    }
}

use crate::{
    failure::{Failure, HtsResult},
    sv_aligned_assembly::{fixed, javaLength, readCount, requiredString},
    sv_aligned_contig::AlignedContig,
    sv_read_metadata::KryoOutput,
    sv_simple_chimera::SimpleChimera,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::{
    fmt,
    io::{self, Read, Write},
};

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
#[allow(non_camel_case_types)]
pub enum AlignmentSignatureBasicType {
    NORMAL,
    UNKNOWN,
    SIMPLE_CHIMERA,
    COMPLEX,
}
#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum ReasonForAlignmentClassificationFailure {
    INCOMPLETE,
    AMBIGUOUS,
    UNINFORMATIVE,
}

#[derive(Debug, PartialEq, Eq)]
pub struct AssemblyContigWithFineTunedAlignments {
    sourceTig: AlignedContig,
    insertionMappings: Vec<String>,
    ambiguous: bool,
    nonCanonical: String,
}

impl AssemblyContigWithFineTunedAlignments {
    pub fn new(contig: AlignedContig) -> Self {
        Self::withMappings(
            contig,
            Vec::new(),
            false,
            NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME.into(),
        )
    }
    pub fn withMappings(
        sourceTig: AlignedContig,
        insertionMappings: Vec<String>,
        ambiguous: bool,
        nonCanonical: String,
    ) -> Self {
        Self {
            sourceTig,
            insertionMappings,
            ambiguous,
            nonCanonical,
        }
    }
    pub fn withNonCanonicalAlignment(
        contig: AlignedContig,
        mappings: Vec<String>,
        ambiguous: bool,
        alignment: Option<&AlignmentInterval>,
    ) -> Self {
        let tag = alignment
            .map(AlignmentInterval::toSATagString)
            .unwrap_or_else(|| NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME.into());
        Self::withMappings(contig, mappings, ambiguous, tag)
    }
    pub fn getSourceContig(&self) -> &AlignedContig {
        &self.sourceTig
    }
    pub fn getAlignments(&self) -> &[AlignmentInterval] {
        self.sourceTig.getAlignments()
    }
    pub fn getHeadAlignment(&self) -> HtsResult<&AlignmentInterval> {
        self.getAlignments().first().ok_or_else(|| {
            Failure(
                3,
                "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
            )
        })
    }
    pub fn getTailAlignment(&self) -> HtsResult<&AlignmentInterval> {
        self.getAlignments().last().ok_or_else(|| {
            Failure(
                3,
                "java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 0".into(),
            )
        })
    }
    pub fn getContigName(&self) -> &str {
        self.sourceTig.getContigName()
    }
    pub fn getContigSequence(&self) -> &[u8] {
        self.sourceTig.getContigSequence()
    }
    pub fn getInsertionMappings(&self) -> &[String] {
        &self.insertionMappings
    }
    pub fn hasChimericAlignments(&self) -> bool {
        self.getAlignments().len() > 1
    }
    pub fn hasEquallyGoodAlnConfigurations(&self) -> bool {
        self.ambiguous
    }
    pub fn getSAtagForGoodMappingToNonCanonicalChromosome(&self) -> &str {
        &self.nonCanonical
    }
    pub fn extractSimpleChimera(&self, dict: &SAMSequenceDictionary) -> HtsResult<SimpleChimera> {
        let [a, b] = self.getAlignments() else {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: assembly contig sent to the wrong path: assumption that contig has only 2 good alignments is violated for\n{self}")));
        };
        SimpleChimera::new(
            a.clone(),
            b.clone(),
            self.insertionMappings.clone(),
            self.getContigName().into(),
            self.nonCanonical.clone(),
            dict,
        )
    }
    pub fn hasIncompletePicture(&self) -> bool {
        match self.getAlignments() {
            [] | [_] => false,
            [a, b] => hasIncompletePictureFromTwoAlignments(a, b),
            [a, middle @ .., b] => {
                let (x, y) = (&a.referenceSpan, &b.referenceSpan);
                if x.getContig() != y.getContig()
                    || a.forwardStrand != b.forwardStrand
                    || x.contains(Some(y))
                    || y.contains(Some(x))
                {
                    return true;
                }
                let (lo, hi) = (x.getStart().min(y.getStart()), x.getEnd().max(y.getEnd()));
                if middle.iter().any(|aln| {
                    let m = &aln.referenceSpan;
                    m.getContig() == x.getContig()
                        && m.getEnd() >= lo
                        && m.getStart() <= hi
                        && (m.getStart() < lo || m.getEnd() > hi)
                }) {
                    return true;
                }
                if a.forwardStrand {
                    x.getStart() >= y.getStart()
                } else {
                    x.getEnd() <= y.getEnd()
                }
            }
        }
    }
    pub fn getAlignmentSignatureBasicType(&self) -> AlignmentSignatureBasicType {
        use AlignmentSignatureBasicType::*;
        if self.ambiguous || self.hasIncompletePicture() {
            return UNKNOWN;
        }
        match self.getAlignments().len() {
            1 if self.insertionMappings.is_empty() => NORMAL,
            0 | 1 => UNKNOWN,
            2 => SIMPLE_CHIMERA,
            _ => COMPLEX,
        }
    }
    pub fn getReasonForAlignmentClassificationFailure(
        &self,
    ) -> HtsResult<ReasonForAlignmentClassificationFailure> {
        use ReasonForAlignmentClassificationFailure::*;
        if self.ambiguous {
            Ok(AMBIGUOUS)
        } else if self.hasIncompletePicture() {
            Ok(INCOMPLETE)
        } else if !self.insertionMappings.is_empty() && !self.hasChimericAlignments() {
            Ok(UNINFORMATIVE)
        } else {
            Err(Failure(3,format!("java.lang.UnsupportedOperationException: operating on contig without a suspicious alignment signature, contig: {self}")))
        }
    }
    pub(crate) fn serialize<W: Write>(&self, out: &mut KryoOutput<W>) -> io::Result<()> {
        self.sourceTig.serialize(out)?;
        out.writeInt(javaLength(self.insertionMappings.len())?)?;
        for m in &self.insertionMappings {
            out.writeString(Some(m))?;
        }
        out.writeBytes(&[self.ambiguous as u8])?;
        out.writeString(Some(&self.nonCanonical))
    }
    pub(crate) fn deserialize(r: &mut impl Read) -> HtsResult<Self> {
        let source = AlignedContig::deserialize(r)?;
        let count = readCount(r)?;
        let mut mappings = Vec::new();
        for _ in 0..count {
            mappings.push(requiredString(r)?);
        }
        Ok(Self::withMappings(
            source,
            mappings,
            fixed::<1>(r)?[0] == 1,
            requiredString(r)?,
        ))
    }
    pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> i32 {
        use rupicard_jdk::java::lang::j_str::JStr;
        let step = |a: i32, b: i32| a.wrapping_mul(31).wrapping_add(b);
        let list = self
            .insertionMappings
            .iter()
            .fold(1, |a, s| step(a, JStr::from(s.as_str()).hashCode()));
        [
            list,
            self.ambiguous as i32,
            JStr::from(self.nonCanonical.as_str()).hashCode(),
        ]
        .into_iter()
        .fold(self.sourceTig.hashCodeWithOperatorHashes(hashes), step)
    }
    pub fn hashCode(&self) -> i32 {
        self.hashCodeWithOperatorHashes(&[0, 1, 2, 3, 4, 5, 6, 7, 8])
    }
}

impl fmt::Display for AssemblyContigWithFineTunedAlignments {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let packed = self
            .getAlignments()
            .iter()
            .map(AlignmentInterval::toPackedString)
            .collect::<Vec<_>>()
            .join(", ");
        write!(f,"AssemblyContigWithFineTunedAlignments{{sourceTig=({}, [{}]), insertionMappings=[{}], hasEquallyGoodAlnConfigurations={}, saTAGForGoodMappingToNonCanonicalChromosome='{}'}}", self.getContigName(),packed,self.insertionMappings.join(", "),self.ambiguous,self.nonCanonical)
    }
}

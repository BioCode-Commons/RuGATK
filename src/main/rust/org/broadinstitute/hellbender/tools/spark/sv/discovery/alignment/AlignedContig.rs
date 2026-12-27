//! Ordering and quality checks for a set of existing alignments.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_alignment_interval::AlignmentInterval,
    sv_contig_alignments_modifier::splitGappedAlignment,
};
use ruhtsjdk::htsjdk::samtools::{util::SequenceUtil, CigarOperator, SAMRecord};
use std::cmp::Ordering;

const ALIGNMENT_MQ_THRESHOLD: i32 = 20;

pub use crate::sv_annotation_utils::getCanonicalChromosomes;
use rupicard_jdk::java::util::linked_hash_set::LinkedHashSet;

const ALIGNMENT_MQ_THRESHOLD_FOR_SPEED_BOOST: i32 = 10;
const COVERAGE_MQ_NORMALIZATION_CONST: f64 = 60.0;

pub struct GoodAndBadMappings<'a> {
    goodMappings: Vec<&'a AlignmentInterval>,
    badMappings: Vec<&'a AlignmentInterval>,
}

impl<'a> GoodAndBadMappings<'a> {
    pub fn getGoodMappings(&self) -> &[&'a AlignmentInterval] { &self.goodMappings }
    pub fn getBadMappings(&self) -> &[&'a AlignmentInterval] { &self.badMappings }
}

impl AlignedContig {
    pub fn parseReadsAndOptionallySplitGappedAlignments(
        noSecondaryAlignments: &[&SAMRecord], gapSplitSensitivity: i32, splitGapped: bool,
    ) -> HtsResult<Self> {
        let first = noSecondaryAlignments.first().ok_or_else(|| {
            Failure(3, "java.lang.IllegalArgumentException: input collection of GATK reads is empty".into())
        })?;
        let primaryAlignment = noSecondaryAlignments.iter().copied()
            .find(|r| !r.getSupplementaryAlignmentFlag())
            .ok_or_else(|| Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: no primary alignment for read {}",
                first.getReadName().unwrap_or("null")
            )))?;
        let cigar = primaryAlignment.getCigar().map_err(|e| Failure(3, e.to_string()))?;
        if cigar.containsOperator(CigarOperator::H) {
            return Err(Failure(3, format!(
                "java.lang.IllegalStateException: assumption that primary alignment does not contain hard clipping is invalid for read: {}",
                primaryAlignment.toString().map_err(|e| Failure(3, e.to_string()))?
            )));
        }
        let mut contigSequence = primaryAlignment.tryGetReadBases()
            .map_err(|e| Failure(3, e.to_string()))?
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?.to_vec();
        let mut parsedAlignments = Vec::new();
        if !primaryAlignment.getReadUnmappedFlag() {
            if primaryAlignment.getReadNegativeStrandFlag() {
                SequenceUtil::reverseComplementInPlace(&mut contigSequence);
            }
            parsedAlignments.reserve(noSecondaryAlignments.len());
            let unClippedContigLength = primaryAlignment.getReadLength();
            for read in noSecondaryAlignments {
                let interval = AlignmentInterval::fromSAMRecord(read)?;
                if splitGapped {
                    parsedAlignments.extend(splitGappedAlignment(interval, gapSplitSensitivity, unClippedContigLength)?);
                } else {
                    parsedAlignments.push(interval);
                }
            }
        }
        Self::new(primaryAlignment.getReadName().unwrap_or("null").into(),
                  contigSequence, Some(parsedAlignments))
    }

    pub fn heuristicSpeedUpWhenFacingManyMappings(
        &self,
        canonicalChromosomes: &LinkedHashSet<&str>,
        maxCanonicalChrAlignerScore: i32,
    ) -> GoodAndBadMappings<'_> {
        let (goodMappings, badMappings) = if self.alignmentIntervals.len() > 10 {
            self.alignmentIntervals.iter().partition(|a| {
                (!canonicalChromosomes.contains(a.referenceSpan.getContig())
                    && a.alnScore > maxCanonicalChrAlignerScore)
                    || a.mapQual > ALIGNMENT_MQ_THRESHOLD_FOR_SPEED_BOOST
            })
        } else {
            (self.alignmentIntervals.iter().collect(), Vec::new())
        };
        GoodAndBadMappings { goodMappings, badMappings }
    }

    pub fn getBetterNonCanonicalMapping<'a>(
        canonicalChromosomes: &LinkedHashSet<&str>,
        goodMappings: &[&'a AlignmentInterval],
        maxCanonicalChrAlignerScore: i32,
    ) -> Option<&'a AlignmentInterval> {
        let (canonical, other): (Vec<_>, Vec<_>) = goodMappings.iter().copied()
            .partition(|a| canonicalChromosomes.contains(a.referenceSpan.getContig()));
        if canonical.is_empty() || other.len() != 1 {
            return None;
        }
        if canonical.len() == 1 && !canonical[0].containsGapOfEqualOrLargerSize(
            Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY,
        ) {
            return None;
        }
        let canonicalScore = Self::computeScoreOfConfiguration(
            &canonical, canonicalChromosomes, maxCanonicalChrAlignerScore,
        );
        let nonCanonicalScore = Self::computeScoreOfConfiguration(
            &other, canonicalChromosomes, maxCanonicalChrAlignerScore,
        );
        // The Java comparison gives equal scores to the non-canonical hit.
        if canonicalScore > nonCanonicalScore { None } else { Some(other[0]) }
    }

    pub fn computeScoreOfConfiguration(
        configuration: &[&AlignmentInterval],
        canonicalChromosomes: &LinkedHashSet<&str>,
        maxCanonicalChrAlignerScore: i32,
    ) -> f64 {
        let explained = Self::computeTigExplainQualOfOneConfiguration(
            configuration, canonicalChromosomes, maxCanonicalChrAlignerScore,
        );
        let mut redundancy = 0i32;
        for (i, first) in configuration.iter().enumerate() {
            for second in &configuration[i + 1..] {
                redundancy = redundancy.wrapping_add(AlignmentInterval::overlapOnContig(first, second));
            }
        }
        explained - f64::from(redundancy)
    }

    fn computeTigExplainQualOfOneConfiguration(
        configuration: &[&AlignmentInterval],
        canonicalChromosomes: &LinkedHashSet<&str>,
        maxCanonicalChrAlignerScore: i32,
    ) -> f64 {
        let mut tigExplainedQual = 0.0;
        for alignment in configuration {
            let mut weight = f64::from(alignment.mapQual) / COVERAGE_MQ_NORMALIZATION_CONST;
            if !canonicalChromosomes.contains(alignment.referenceSpan.getContig()) {
                let bound = if alignment.alnScore > maxCanonicalChrAlignerScore { 1.0 } else { 0.0 };
                weight = weight.max(bound);
            }
            tigExplainedQual += weight * f64::from(alignment.getSizeOnRead());
        }
        tigExplainedQual
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct AlignedContig {
    contigName: String,
    contigSequence: Vec<u8>,
    alignmentIntervals: Vec<AlignmentInterval>,
}

impl AlignedContig {
    pub fn new(
        contigName: String,
        contigSequence: Vec<u8>,
        alignmentIntervals: Option<Vec<AlignmentInterval>>,
    ) -> HtsResult<Self> {
        let mut alignmentIntervals = alignmentIntervals.ok_or_else(|| Failure(3, format!(
            "java.lang.IllegalArgumentException: AlignedContig being constructed with null alignments: {contigName}"
        )))?;
        alignmentIntervals.sort_by(Self::getAlignmentIntervalComparator);
        Ok(Self { contigName, contigSequence, alignmentIntervals })
    }

    fn getAlignmentIntervalComparator(a: &AlignmentInterval, b: &AlignmentInterval) -> Ordering {
        a.startInAssembledContig.cmp(&b.startInAssembledContig)
            .then_with(|| a.referenceSpan.getContig().encode_utf16()
                .cmp(b.referenceSpan.getContig().encode_utf16()))
            .then_with(|| a.referenceSpan.getStart().cmp(&b.referenceSpan.getStart()))
    }

    pub fn getContigName(&self) -> &str { &self.contigName }
    pub fn getContigSequence(&self) -> &[u8] { &self.contigSequence }
    pub fn isUnmapped(&self) -> bool { self.alignmentIntervals.is_empty() }
    pub fn getAlignments(&self) -> &[AlignmentInterval] { &self.alignmentIntervals }

    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }

    pub fn hashCode(&self) -> i32 {
        self.hashCodeWithOperatorHashes(&[0, 1, 2, 3, 4, 5, 6, 7, 8])
    }

    pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> i32 {
        use rupicard_jdk::java::lang::j_str::JStr;
        let name = JStr::from(self.contigName.as_str()).hashCode();
        let bases = self.contigSequence.iter().fold(1i32, |h, &b| {
            h.wrapping_mul(31).wrapping_add(i32::from(b as i8))
        });
        let intervals = self.alignmentIntervals.iter().fold(1i32, |h, interval| {
            h.wrapping_mul(31).wrapping_add(interval.hashCodeWithOperatorHashes(hashes))
        });
        name.wrapping_mul(31).wrapping_add(bases).wrapping_mul(31).wrapping_add(intervals)
    }

    pub(crate) fn serialize<W: std::io::Write>(
        &self, output: &mut crate::sv_read_metadata::KryoOutput<W>,
    ) -> std::io::Result<()> {
        use crate::sv_aligned_assembly::javaLength;
        output.writeString(Some(&self.contigName))?;
        output.writeInt(javaLength(self.contigSequence.len())?)?;
        output.writeBytes(&self.contigSequence)?;
        output.writeInt(javaLength(self.alignmentIntervals.len())?)?;
        for interval in &self.alignmentIntervals {
            interval.serialize(output)?;
        }
        Ok(())
    }

    pub(crate) fn deserialize(input: &mut impl std::io::Read) -> HtsResult<Self> {
        use crate::sv_aligned_assembly::{readCount, readInt, requiredString, underflow};
        use std::io::Read;
        let contigName = requiredString(input)?;
        let nBases = readInt(input)?;
        if nBases < 0 {
            return Err(Failure(3, format!("java.lang.NegativeArraySizeException: {nBases}")));
        }
        let mut contigSequence = Vec::with_capacity((nBases as usize).min(8192));
        input.take(nBases as u64).read_to_end(&mut contigSequence)
            .map_err(|err| Failure(3, err.to_string()))?;
        if contigSequence.len() != nBases as usize {
            return Err(underflow());
        }
        let nAlignments = readCount(input)?;
        let mut alignmentIntervals = Vec::with_capacity(nAlignments.min(128));
        for _ in 0..nAlignments {
            alignmentIntervals.push(AlignmentInterval::deserialize(input)?);
        }
        // The Kryo constructor preserves wire order, unlike the public constructor.
        Ok(Self { contigName, contigSequence, alignmentIntervals })
    }

    pub fn hasGoodMQ(&self) -> bool {
        if self.alignmentIntervals.len() < 2 {
            return self.alignmentIntervals.first().is_some_and(|a| a.mapQual > ALIGNMENT_MQ_THRESHOLD);
        }
        let mut notBadMappingsCount = 0;
        for alignment in &self.alignmentIntervals {
            if alignment.mapQual > ALIGNMENT_MQ_THRESHOLD {
                if alignment.containsGapOfEqualOrLargerSize(Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY) {
                    return true;
                }
                notBadMappingsCount += 1;
            }
        }
        notBadMappingsCount > 1
    }

    pub fn simpleChimeraWithStichableAlignments(
        intervalOne: &AlignmentInterval,
        intervalTwo: &AlignmentInterval,
    ) -> HtsResult<bool> {
        if intervalOne.startInAssembledContig > intervalTwo.startInAssembledContig {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: Assumption that input intervals are sorted by their starts on read is violated.\tFirst: {}\tSecond: {}",
                intervalOne.toPackedString(), intervalTwo.toPackedString())));
        }
        if intervalOne.referenceSpan.getContig() != intervalTwo.referenceSpan.getContig()
            || intervalOne.forwardStrand != intervalTwo.forwardStrand
            || intervalOne.containsOnRead(intervalTwo) || intervalTwo.containsOnRead(intervalOne)
            || intervalOne.containsOnRef(intervalTwo) || intervalTwo.containsOnRef(intervalOne)
        {
            return Ok(false);
        }
        let overlapOnContig = AlignmentInterval::overlapOnContig(intervalOne, intervalTwo);
        let overlapOnRefSpan = AlignmentInterval::overlapOnRefSpan(intervalOne, intervalTwo)?;
        if overlapOnContig == 0 && overlapOnRefSpan == 0 {
            Ok(intervalTwo.referenceSpan.getStart().wrapping_sub(intervalOne.referenceSpan.getEnd()) == 1
                && intervalTwo.startInAssembledContig.wrapping_sub(intervalOne.endInAssembledContig) == 1)
        } else {
            Ok(overlapOnContig == overlapOnRefSpan)
        }
    }
}

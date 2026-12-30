//! GATKRead and supplementary-alignment representations used by SVFastqUtils.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::{computeAssociatedDistOnRead, countClippedBasesForTail, countUnclippedReadBases, invertCigar},
    failure::{Failure, HtsResult},
    read_walker_native::mapped,
    simple_interval::SimpleInterval,
    sv_interval::SVInterval,
    sv_contig_alignments_modifier::AlnModType,
    sv_strand::Strand,
    tail::Tail,
};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarOperator, SAMRecord, SAMTag};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::fmt::{self, Write};

pub const NO_NM: i32 = -1;
pub const NO_AS: i32 = -1;
pub const SA_TAG_INTERVAL_SEPARATOR_STR: &str = ";";
pub const SA_TAG_FIELD_SEPARATOR: &str = ",";
pub const NO_VALUE_STR: &str = ".";

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct AlignmentInterval {
    pub referenceSpan: SimpleInterval,
    pub startInAssembledContig: i32,
    pub endInAssembledContig: i32,
    pub cigarAlong5to3DirectionOfContig: Cigar,
    pub forwardStrand: bool,
    pub mapQual: i32,
    pub mismatches: i32,
    pub alnScore: i32,
    pub alnModType: AlnModType,
}

fn invalid(message: impl fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

fn opaqueBwaIdentity(alignment: &crate::bwa_mem_alignment::BwaMemAlignment<'_>) -> u32 {
    use std::{collections::hash_map::RandomState, hash::BuildHasher, sync::OnceLock};
    static IDENTITIES: OnceLock<RandomState> = OnceLock::new();
    // Java Object.toString uses a process-specific identity hash, not an
    // address. Preserve its opaque hexadecimal form without printing a native
    // pointer. Repeated observations of the same borrowed object are stable.
    IDENTITIES
        .get_or_init(RandomState::new)
        .hash_one(alignment as *const _ as usize) as u32
}

fn parseInteger(value: &str) -> HtsResult<i32> {
    parseInt(&JStr::from_slice(&value.encode_utf16().collect::<Vec<_>>()))
        .map_err(|_| Failure(3, format!("java.lang.NumberFormatException: For input string: \"{value}\"")))
}

fn parseZeroOrPositiveInt(value: &str, defaultValue: i32, errorMessage: &str) -> HtsResult<i32> {
    if value == NO_VALUE_STR {
        return Ok(defaultValue);
    }
    let parsed = parseInteger(value)
        .map_err(|_| invalid(format!("{errorMessage}; not a valid integer in: {value}")))?;
    if parsed < 0 {
        return Err(invalid(format!("{errorMessage}: {value}")));
    }
    Ok(parsed)
}

impl AlignmentInterval {
    /// Translate the original zero-based BWA result into a one-based SV
    /// interval, retaining the assembled-contig direction of its CIGAR.
    pub fn fromBwaMemAlignment(
        alignment: &crate::bwa_mem_alignment::BwaMemAlignment<'_>,
        refNames: &[String],
        unclippedContigLength: i32,
    ) -> HtsResult<Self> {
        let name = usize::try_from(alignment.refId).ok().and_then(|i| refNames.get(i))
            .ok_or_else(|| Failure(3, format!("java.lang.IndexOutOfBoundsException: Index: {}, Size: {}", alignment.refId, refNames.len())))?;
        let referenceSpan = SimpleInterval::new(Some(name), alignment.refStart.wrapping_add(1), alignment.refEnd)
            .map_err(invalid)?;
        let forwardStrand = alignment.samFlag & 0x10 == 0;
        let cigar = alignment.cigar.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let cigar = Cigar::fromCigarString(cigar).map_err(invalid)?;
        let cigarAlong5to3DirectionOfContig = if forwardStrand { cigar } else { invertCigar(&cigar) };
        let hard = cigarAlong5to3DirectionOfContig.getCigarElements().iter()
            .filter(|e| e.getOperator() == CigarOperator::H)
            .fold(0i32, |sum, e| sum.wrapping_add(e.getLength()));
        if cigarAlong5to3DirectionOfContig.getReadLength().wrapping_add(hard) != unclippedContigLength {
            // BwaMemAlignment has Object.toString in the pinned original.
            // Its identity suffix cannot be compared across processes.
            return Err(invalid(format!("contig length provided in constructor and inferred length by computation are different: {unclippedContigLength}\torg.broadinstitute.hellbender.utils.bwa.BwaMemAlignment@{:x}", opaqueBwaIdentity(alignment))));
        }
        let (startInAssembledContig, endInAssembledContig) = if forwardStrand {
            (alignment.seqStart.wrapping_add(1), alignment.seqEnd)
        } else {
            (unclippedContigLength.wrapping_sub(alignment.seqEnd).wrapping_add(1), unclippedContigLength.wrapping_sub(alignment.seqStart))
        };
        Ok(Self {
            referenceSpan, startInAssembledContig, endInAssembledContig,
            cigarAlong5to3DirectionOfContig, forwardStrand,
            mapQual: alignment.mapQual.max(0), mismatches: alignment.nMismatches,
            alnScore: alignment.alignerScore, alnModType: AlnModType::NONE,
        })
    }

    pub fn hashCode(&self) -> i32 {
        self.hashCodeWithOperatorHashes(&[0, 1, 2, 3, 4, 5, 6, 7, 8])
    }

    pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> i32 {
        let fields = [
            self.startInAssembledContig, self.endInAssembledContig,
            self.cigarAlong5to3DirectionOfContig.hashCodeWithOperatorHashes(hashes),
            i32::from(self.forwardStrand), self.mapQual, self.mismatches,
            self.alnScore, self.alnModType as i32,
        ];
        fields.into_iter().fold(self.referenceSpan.hashCode(), |h, v| {
            h.wrapping_mul(31).wrapping_add(v)
        })
    }

    pub(crate) fn serialize<W: std::io::Write>(
        &self, output: &mut crate::sv_read_metadata::KryoOutput<W>,
    ) -> std::io::Result<()> {
        output.writeString(Some(self.referenceSpan.getContig()))?;
        output.writeInt(self.referenceSpan.getStart())?;
        output.writeInt(self.referenceSpan.getEnd())?;
        output.writeInt(self.startInAssembledContig)?;
        output.writeInt(self.endInAssembledContig)?;
        output.writeString(Some(&self.cigarAlong5to3DirectionOfContig.toString()))?;
        output.writeBytes(&[u8::from(self.forwardStrand)])?;
        output.writeInt(self.mapQual)?;
        output.writeInt(self.mismatches)?;
        output.writeInt(self.alnScore)?;
        output.writeInt(self.alnModType as i32)
    }

    pub(crate) fn deserialize(input: &mut impl std::io::Read) -> HtsResult<Self> {
        use crate::sv_aligned_assembly::{fixed, readInt, requiredString};
        let contig = requiredString(input)?;
        let referenceSpan = SimpleInterval::new(Some(&contig), readInt(input)?, readInt(input)?)
            .map_err(|e| Failure(3, e.to_string()))?;
        let startInAssembledContig = readInt(input)?;
        let endInAssembledContig = readInt(input)?;
        let cigarAlong5to3DirectionOfContig =
            Cigar::fromCigarString(&requiredString(input)?).map_err(invalid)?;
        let forwardStrand = fixed::<1>(input)?[0] == 1;
        let mapQual = readInt(input)?;
        let mismatches = readInt(input)?;
        let alnScore = readInt(input)?;
        let alnModType = match readInt(input)? {
            0 => AlnModType::NONE,
            1 => AlnModType::UNDERGONE_OVERLAP_REMOVAL,
            2 => AlnModType::EXTRACTED_FROM_LARGER_ALIGNMENT,
            3 => AlnModType::FROM_SPLIT_GAPPED_ALIGNMENT,
            i => return Err(Failure(3, format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length 4"
            ))),
        };
        Ok(Self { referenceSpan, startInAssembledContig, endInAssembledContig,
            cigarAlong5to3DirectionOfContig, forwardStrand, mapQual, mismatches, alnScore, alnModType })
    }

    pub fn fromSATag(samSAtagString: &str) -> HtsResult<Self> {
        let text = samSAtagString.strip_suffix(';').unwrap_or(samSAtagString);
        if text.contains(';') {
            return Err(invalid("the input string cannot contain more than one interval"));
        }
        let mut fields = text.trim_end_matches(',').split(SA_TAG_FIELD_SEPARATOR);
        let (Some(contig), Some(start), Some(strand), Some(rawCigar), Some(quality)) =
            (fields.next(), fields.next(), fields.next(), fields.next(), fields.next())
        else {
            return Err(invalid(format!(
                "the input SA string at least must contain 5 parts: {samSAtagString}"
            )));
        };
        let start = parseInteger(start)?;
        let forward = Strand::decode(strand).map_err(invalid)? == Strand::POSITIVE;
        let original = Cigar::fromCigarString(rawCigar).map_err(invalid)?;
        let cigar = if forward { original } else { invertCigar(&original) };
        let mapQual = parseZeroOrPositiveInt(quality, 255, "invalid mapping quality")?;
        if mapQual > 255 {
            return Err(invalid("the mapping quality must be in the range [0, 255]"));
        }
        let nm = parseZeroOrPositiveInt(fields.next().unwrap_or("."), NO_NM, "invalid number of mismatches")?;
        let score = parseZeroOrPositiveInt(fields.next().unwrap_or("."), NO_AS, "invalid alignment score")?;
        let end = start.wrapping_add(cigar.getReferenceLength()).wrapping_sub(1).max(start);
        let span = SimpleInterval::new(Some(contig), start, end).map_err(|e| Failure(3, e.to_string()))?;
        Self::original(span, cigar, forward, mapQual, nm, score)
    }

    pub fn fromRead(read: &SAMRecord) -> HtsResult<Self> {
        if !mapped(read) {
            return Err(invalid(format!(
                "read being used to construct AlignmentInterval is unmapped: {} UNMAPPED",
                read.getReadName().unwrap_or("null")
            )));
        }
        Self::fromMappedSAMRecord(read)
    }

    pub fn fromSAMRecord(read: &SAMRecord) -> HtsResult<Self> {
        if read.getReadUnmappedFlag() {
            return Err(invalid(format!(
                "sam record being used to construct AlignmentInterval is unmapped: {}",
                read.toString().map_err(invalid)?
            )));
        }
        Self::fromMappedSAMRecord(read)
    }

    fn fromMappedSAMRecord(read: &SAMRecord) -> HtsResult<Self> {
        let span = SimpleInterval::new(
            Some(read.getReferenceName()),
            read.getAlignmentStart(),
            read.getAlignmentEnd().map_err(invalid)?,
        ).map_err(|e| Failure(3, e.to_string()))?;
        let forward = !read.getReadNegativeStrandFlag();
        let raw = read.getCigar().map_err(invalid)?;
        let cigar = if forward { raw.clone() } else { invertCigar(raw) };
        let nm = read.getIntegerAttribute(SAMTag::NM).map_err(invalid)?.unwrap_or(NO_NM);
        let score = read.getIntegerAttribute(SAMTag::AS).map_err(invalid)?.unwrap_or(NO_AS);
        Self::original(span, cigar, forward, read.getMappingQuality(), nm, score)
    }

    fn original(
        referenceSpan: SimpleInterval, cigar: Cigar, forwardStrand: bool,
        mapQual: i32, mismatches: i32, alnScore: i32,
    ) -> HtsResult<Self> {
        let startInAssembledContig = 1i32.wrapping_add(
            countClippedBasesForTail(&cigar, Tail::LEFT).map_err(invalid)?,
        );
        let endInAssembledContig = countUnclippedReadBases(&cigar).wrapping_sub(
            countClippedBasesForTail(&cigar, Tail::RIGHT).map_err(invalid)?,
        );
        Ok(Self {
            referenceSpan, startInAssembledContig, endInAssembledContig,
            cigarAlong5to3DirectionOfContig: cigar, forwardStrand, mapQual, mismatches, alnScore,
            alnModType: AlnModType::NONE,
        })
    }

    pub(crate) fn checkValidArgument(
        cigar: &Cigar, referenceSpan: &SimpleInterval, readStart: i32, readEnd: i32,
    ) -> HtsResult<()> {
        // A split block is bounded by alignment operators. Any terminal
        // insertion outside those bounds has already become a soft clip.
        let softClippedBases = cigar.getCigarElements().iter()
            .filter(|ce| ce.getOperator() == CigarOperator::S)
            .fold(0i32, |sum, ce| sum.wrapping_add(ce.getLength()));
        let readLength = cigar.getReadLength().wrapping_sub(softClippedBases);
        if cigar.getReferenceLength() != referenceSpan.size()
            || readLength != readEnd.wrapping_sub(readStart).wrapping_add(1)
        {
            return Err(invalid(format!(
                "Encountering invalid arguments for constructing alignment,\tcigar: {cigar} ref.span: {referenceSpan} read span: {readStart}-{readEnd}"
            )));
        }
        Ok(())
    }

    pub fn cigarAlongReference(&self) -> Cigar {
        if self.forwardStrand {
            self.cigarAlong5to3DirectionOfContig.clone()
        } else {
            invertCigar(&self.cigarAlong5to3DirectionOfContig)
        }
    }

    pub fn toSATagString(&self) -> String {
        let mut result = String::with_capacity(100);
        self.appendSATagString(&mut result);
        result
    }

    pub fn appendSATagString<'a>(&self, builder: &'a mut String) -> &'a mut String {
        let dir = if self.forwardStrand { Strand::POSITIVE } else { Strand::NEGATIVE };
        let _ = write!(builder, "{},{},{dir},", self.referenceSpan.getContig(), self.referenceSpan.getStart());
        if self.forwardStrand {
            let _ = write!(builder, "{}", self.cigarAlong5to3DirectionOfContig);
        } else {
            let _ = write!(builder, "{}", self.cigarAlongReference());
        }
        let _ = write!(builder, ",{}", self.mapQual);
        match (self.mismatches, self.alnScore) {
            (NO_NM, NO_AS) => {}
            (NO_NM, score) => { let _ = write!(builder, ",.,{score}"); }
            (nm, NO_AS) => { let _ = write!(builder, ",{nm}"); }
            (nm, score) => { let _ = write!(builder, ",{nm},{score}"); }
        }
        builder
    }

    pub fn toPackedString(&self) -> String {
        let dir = if self.forwardStrand { "+" } else { "-" };
        format!("{}_{}_{}_{dir}_{}_{}_{}_{}_{}", self.startInAssembledContig,
            self.endInAssembledContig, self.referenceSpan, self.cigarAlong5to3DirectionOfContig,
            self.mapQual, self.mismatches, self.alnScore, self.alnModType)
    }

    pub fn containsGapOfEqualOrLargerSize(&self, gapSize: i32) -> bool {
        self.cigarAlong5to3DirectionOfContig.getCigarElements().iter()
            .any(|e| e.getOperator().isIndel() && e.getLength() >= gapSize)
    }

    pub fn getSizeOnRead(&self) -> i32 {
        self.endInAssembledContig.wrapping_sub(self.startInAssembledContig).wrapping_add(1)
    }

    pub fn containsOnRef(&self, other: &Self) -> bool {
        self.referenceSpan.contains(Some(&other.referenceSpan))
    }

    pub fn containsOnRead(&self, other: &Self) -> bool {
        self.startInAssembledContig <= other.startInAssembledContig
            && self.endInAssembledContig >= other.endInAssembledContig
    }

    pub fn overlapOnContig(one: &Self, two: &Self) -> i32 {
        let end = one.endInAssembledContig.wrapping_add(1).min(two.endInAssembledContig.wrapping_add(1));
        end.wrapping_sub(one.startInAssembledContig.max(two.startInAssembledContig)).max(0)
    }

    pub fn overlapOnRefSpan(one: &Self, two: &Self) -> HtsResult<i32> {
        if one.referenceSpan.getContig() != two.referenceSpan.getContig() {
            return Ok(0);
        }
        let span = |x: &Self| SVInterval::new(
            0, x.referenceSpan.getStart(), x.referenceSpan.getEnd().wrapping_add(1),
        );
        Ok(span(one)?.overlapLen(span(two)?))
    }

    pub fn readIntervalAlignedToRefSpan(&self, other: &SimpleInterval) -> HtsResult<(i32, i32)> {
        if !other.overlaps(Some(&self.referenceSpan)) {
            return Ok((-1, -1));
        }
        let start = self.startInAssembledContig;
        let end = self.endInAssembledContig;
        if other.contains(Some(&self.referenceSpan)) {
            return Ok((start, end));
        }
        let cigar = &self.cigarAlong5to3DirectionOfContig;
        let hardClipOffset = cigar.getFirstCigarElement()
            .filter(|ce| ce.getOperator() == CigarOperator::H)
            .map_or(0, |ce| ce.getLength());
        let mut from = (other.getStart() - self.referenceSpan.getStart()).max(0);
        let mut to = (self.referenceSpan.getEnd() - other.getEnd()).max(0);
        if !self.forwardStrand {
            std::mem::swap(&mut from, &mut to);
        }
        let distance = |pos: i32, dist, backward| {
            if dist == 0 {
                Ok(0)
            } else {
                computeAssociatedDistOnRead(cigar, pos.wrapping_sub(hardClipOffset), dist, backward)
                    .map_err(invalid)
            }
        };
        Ok((start.wrapping_add(distance(start, from, false)?), end.wrapping_sub(distance(end, to, true)?)))
    }
}

impl fmt::Display for AlignmentInterval {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.toSATagString())
    }
}

#[cfg(test)]
mod bwa_conversion_tests {
    use super::*;
    use crate::bwa_mem_alignment::BwaMemAlignment;
    fn alignment() -> BwaMemAlignment<'static> {
        BwaMemAlignment { samFlag: 0, refId: 0, refStart: 100, refEnd: 110,
            seqStart: 3, seqEnd: 13, mapQual: 60, nMismatches: 2,
            alignerScore: 7, suboptimalScore: 0, cigar: Some("3S10M7S"),
            mdTag: None, xaTag: None, mateRefId: -1, mateRefStart: -1, templateLen: 0 }
    }
    #[test]
    fn single_sequence_forward_bwa_coordinates_and_annotations() {
        let a = AlignmentInterval::fromBwaMemAlignment(&alignment(), &["chrSynthetic".into()], 20).unwrap();
        assert_eq!(a.referenceSpan.toString(), "chrSynthetic:101-110");
        assert_eq!((a.startInAssembledContig, a.endInAssembledContig), (4, 13));
        assert_eq!(a.cigarAlong5to3DirectionOfContig.toString(), "3S10M7S");
        assert!(a.forwardStrand);
        assert_eq!((a.mapQual, a.mismatches, a.alnScore, a.alnModType), (60, 2, 7, AlnModType::NONE));
    }
    #[test]
    fn single_sequence_reverse_hard_clips_keep_unclipped_contig_frame() {
        let mut raw = alignment();raw.samFlag = 0x10;raw.cigar = Some("2H3S10M7S1H");raw.mapQual = -3;
        let a = AlignmentInterval::fromBwaMemAlignment(&raw, &["chrSynthetic".into()], 23).unwrap();
        assert_eq!((a.startInAssembledContig, a.endInAssembledContig), (11, 20));
        assert_eq!(a.cigarAlong5to3DirectionOfContig.toString(), "1H7S10M3S2H");
        assert!(!a.forwardStrand);assert_eq!(a.mapQual, 0);
        assert_eq!(a.referenceSpan.toString(), "chrSynthetic:101-110");
    }
    #[test]
    fn single_sequence_length_disagreement_is_rejected() {
        let error = AlignmentInterval::fromBwaMemAlignment(&alignment(), &["chrSynthetic".into()], 19).unwrap_err();
        assert_eq!(error.0, 3);
        assert!(error.1.starts_with("java.lang.IllegalArgumentException: contig length provided in constructor and inferred length by computation are different: 19\torg.broadinstitute.hellbender.utils.bwa.BwaMemAlignment@"));
    }
    #[test]
    fn single_sequence_error_identity_is_opaque_and_stable() {
        let raw = alignment();
        let first = AlignmentInterval::fromBwaMemAlignment(&raw, &["chrSynthetic".into()], 19).unwrap_err();
        let second = AlignmentInterval::fromBwaMemAlignment(&raw, &["chrSynthetic".into()], 19).unwrap_err();
        assert_eq!(first.1, second.1);
        let suffix = first.1.rsplit_once('@').unwrap().1;
        assert!(!suffix.is_empty() && suffix.len() <= 8);
        assert_eq!(u32::from_str_radix(suffix, 16).unwrap(), opaqueBwaIdentity(&raw));
    }
}

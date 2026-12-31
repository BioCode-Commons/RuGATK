//! Per-read Permutect features after allele selection and subsampling.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    m2_argument_collection::PermutectDatasetMode,
    queryname_sam::{exception, sam_error},
    read_utils_native::{getReadIndexForReferenceCoordinate, getSoftStart},
    simple_interval::SimpleInterval,
    smith_waterman::{self, Operator, OverhangStrategy, ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS},
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord, SAMTag};
use std::collections::HashMap;

pub const DEFAULT_BASE_QUALITY: i32 = 25;
const FEATURES_PER_RANGE: usize = 5;
const RANGES: [i32; 3] = [5, 10, 20];
pub const NUM_RANGED_FEATURES: usize = FEATURES_PER_RANGE * RANGES.len();
const VERY_BAD_QUAL_THRESHOLD: i8 = 10;
const BAD_QUAL_THRESHOLD: i8 = 20;

pub type ReadVector = [Option<i32>; 10 + NUM_RANGED_FEATURES];

fn at(bytes: &[u8], i: i32) -> HtsResult<u8> {
    bytes.get(i as usize).copied().ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", bytes.len()),
        )
    })
}

// BaseQuality.getBaseQuality and ReadPosition.getPosition use the same CIGAR
// projection. Only the former requires a read-consuming operator.
fn positionFeatures(read: &SAMRecord, site: &SimpleInterval) -> HtsResult<(i32, i32)> {
    let position = site.getStart();
    let fallback = (DEFAULT_BASE_QUALITY, 0);
    if position < read.getAlignmentStart() || read.getAlignmentEnd().map_err(sam_error)? < position
    {
        return Ok(fallback);
    }
    let cigar = read.getCigar().map_err(sam_error)?;
    let Some((offset, op)) =
        getReadIndexForReferenceCoordinate(getSoftStart(read)?, cigar, position)
    else {
        return Ok(fallback);
    };
    let quality = if op.consumesReadBases() {
        i32::from(at(read.getBaseQualities().unwrap_or_default(), offset)? as i8)
    } else {
        DEFAULT_BASE_QUALITY
    };
    let hard = |e: &ruhtsjdk::htsjdk::samtools::CigarElement| {
        if e.getOperator() == CigarOperator::H {
            e.getLength()
        } else {
            0
        }
    };
    let left = offset.wrapping_add(cigar.getFirstCigarElement().map_or(0, hard));
    let right = read
        .getReadLength()
        .wrapping_sub(1)
        .wrapping_sub(offset)
        .wrapping_add(cigar.getLastCigarElement().map_or(0, hard));
    Ok((quality, left.min(right)))
}

/// One vector per read, with the read group index in slot zero. A missing
/// best haplotype leaves the fifteen ranged features at their initial zero.
pub fn featurize(
    read: &SAMRecord,
    vc: &SimpleInterval,
    bestHaplotype: Option<&[u8]>,
    mode: PermutectDatasetMode,
    readGroupIndices: &HashMap<String, i32>,
    mut warn: impl FnMut(&str),
) -> HtsResult<ReadVector> {
    let mut result = [Some(0); 10 + NUM_RANGED_FEATURES];
    let group = read
        .getStringAttribute(SAMTag::RG)
        .map_err(|e| exception(e.className(), e))?;
    result[0] = group.and_then(|name| readGroupIndices.get(name).copied());
    result[1] = Some(read.getMappingQuality());
    let (baseQuality, readPositionOfVariantStart) = positionFeatures(read, vc)?;
    result[2] = Some(baseQuality);
    let flags = read.getFlags();
    result[3] = Some(i32::from(flags & 0x41 == 0x41));
    result[4] = Some(i32::from(flags & 0x10 != 0));
    result[5] = Some(readPositionOfVariantStart);
    let mut length = read.getReadLength();
    for elem in read.getCigar().map_err(sam_error)?.getCigarElements() {
        if elem.getOperator() == CigarOperator::H {
            length = length.wrapping_add(elem.getLength());
        }
    }
    result[6] = Some(length.wrapping_sub(readPositionOfVariantStart));
    let fragmentLength = read.getInferredInsertSize().wrapping_abs();
    result[7] = Some(fragmentLength);
    match mode {
        PermutectDatasetMode::ILLUMINA => {
            if flags & 1 == 0 {
                return Err(exception(
                    "java.lang.IllegalStateException",
                    "Cannot get mate information for an unpaired read",
                ));
            }
            let mate = if flags & 8 != 0 || read.getMateReferenceName() == "*" {
                0
            } else {
                read.getMateAlignmentStart()
            };
            let start = mate.min(read.getUnclippedStart().map_err(sam_error)?);
            result[8] = Some(vc.getStart().wrapping_sub(start));
            result[9] = Some(start.wrapping_add(fragmentLength).wrapping_sub(vc.getEnd()));
        }
        PermutectDatasetMode::ULTIMA => {
            // A missing si stays null in the vector. The floating-point rq
            // is unboxed and multiplied in single precision before narrowing.
            use crate::gatk_exception::GATKException;
            use ruhtsjdk::htsjdk::samtools::SAMTagValue as Tag;
            use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
            let attr = |tag: &str| {
                read.getAttribute(tag)
                    .map_err(|e| exception(e.className(), e))
            };
            let mismatch = |tag| GATKException::ReadAttributeTypeMismatch(tag, "integer");
            result[8] = match attr("si")? {
                None => None,
                Some(Tag::String(text)) => {
                    Some(parseInt(&JStr::from(text.as_str())).map_err(|_| mismatch("si"))?)
                }
                Some(Tag::Character(c)) => Some(
                    parseInt(&JStr::from(String::from_utf16_lossy(&[*c]).as_str()))
                        .map_err(|_| mismatch("si"))?,
                ),
                Some(n) => Some(
                    n.asInteger()
                        .and_then(|x| i32::try_from(x).ok())
                        .ok_or_else(|| mismatch("si"))?,
                ),
            };
            let rq = match attr("rq")? {
                None => return Err(exception("java.lang.NullPointerException", "Cannot invoke \"java.lang.Float.floatValue()\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getAttributeAsFloat(String)\" is null")),
                Some(x) => crate::read_utils_native::asFloatAttribute(x).ok_or_else(||mismatch("rq"))?,
            };
            result[9] = Some((1000.0_f32 * rq) as i32);
        }
    }
    if let Some(haplotype) = bestHaplotype {
        let values = rangedFeatures(read, haplotype, readPositionOfVariantStart)?;
        for (dst, n) in result[10..].iter_mut().zip(values) {
            *dst = Some(n);
        }
    } else {
        warn(&format!(
            "Best haplotypes don't contain read {} at position {}:{}.",
            read.getReadName().unwrap_or("null"),
            vc.getContig(),
            vc.getStart()
        ));
    }
    if result.len() as i32 != mode.getNumReadFeatures() + 1 {
        return Err(exception(
            "java.lang.IllegalStateException",
            "Wrong number of features",
        ));
    }
    Ok(result)
}

/// Traverse the Smith-Waterman CIGAR in AlignmentStateMachine order without
/// replacing the original read's CIGAR. Its only operators are M, I, D, S.
/// A deletion keeps the preceding read offset, including for range selection.
fn rangedFeatures(
    read: &SAMRecord,
    haplotype: &[u8],
    position: i32,
) -> HtsResult<[i32; NUM_RANGED_FEATURES]> {
    let bases = read.getReadBases().unwrap_or_default();
    let qualities = read.getBaseQualities().unwrap_or_default();
    let alignment = smith_waterman::align(
        haplotype,
        bases,
        ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS,
        OverhangStrategy::SoftClip,
    )
    .map_err(|m| exception("java.lang.IllegalArgumentException", m))?;
    let mut result = [0; NUM_RANGED_FEATURES];
    let mut readOffset = -1i32;
    let mut genomeOffset = alignment.alignment_offset.wrapping_sub(1);
    let cigar = &alignment.cigar;
    let malformed = |edge: &str| {
        Failure(2,format!("Read {} {}:{}-{} is malformed: read {edge} with deletion. Cigar: {}. Although the SAM spec technically permits such reads, this is often indicative of malformed files.",read.getReadName().unwrap_or("null"),read.getReferenceName(),read.getAlignmentStart(),read.getAlignmentStart().wrapping_sub(1).wrapping_add(cigar.iter().filter(|e|matches!(e.operator,Operator::Match|Operator::Deletion)).map(|e|e.length as i32).sum::<i32>()),alignment.cigar_string()))
    };
    for (i, element) in cigar.iter().enumerate() {
        if matches!(element.operator, Operator::SoftClip | Operator::Insertion) {
            readOffset = readOffset.wrapping_add(element.length as i32);
            continue;
        }
        let deletion = element.operator == Operator::Deletion;
        if deletion && readOffset < 0 {
            return Err(malformed("starts"));
        }
        for step in 0..element.length {
            genomeOffset = genomeOffset.wrapping_add(1);
            if !deletion {
                readOffset = readOffset.wrapping_add(1);
            }
            let distance = readOffset.wrapping_sub(position).wrapping_abs();
            let Some(range) = RANGES.iter().position(|&limit| distance <= limit) else {
                continue;
            };
            let slot = range * FEATURES_PER_RANGE;
            if step + 1 == element.length {
                if let Some(next) = cigar
                    .get(i + 1)
                    .filter(|next| next.operator == Operator::Insertion)
                {
                    let following = cigar[i + 2..]
                        .iter()
                        .find(|op| matches!(op.operator, Operator::Match | Operator::Deletion));
                    let len = following
                        .filter(|op| !deletion && op.operator == Operator::Deletion)
                        .unwrap_or(next)
                        .length;
                    result[slot] += len as i32;
                }
            }
            if deletion {
                result[slot + 1] += 1;
                continue;
            }
            let base = at(bases, readOffset)?;
            let q = at(qualities, readOffset)? as i8;
            result[slot + 2] += i32::from(base != at(haplotype, genomeOffset)?);
            if q < VERY_BAD_QUAL_THRESHOLD {
                result[slot + 3] += 1;
            } else if q < BAD_QUAL_THRESHOLD {
                result[slot + 4] += 1;
            }
        }
        if deletion && i + 1 == cigar.len() {
            return Err(malformed("ends"));
        }
    }
    Ok(result)
}

use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use rupicard_jdk::java::util::random::Random;

/// One bestAllelesBreakingTies result in the sample's original evidence
/// order. The fragment likelihood lookup supplies the last best haplotype
/// associated with this read, or None if the read was not assigned.
pub struct ReadEvidence<'a> {
    pub read: &'a SAMRecord,
    pub allele: Option<usize>,
    pub confidence: f64,
    pub bestHaplotype: Option<&'a [u8]>,
}

/// Collections.shuffle has a separate Random instance. Its draws must not
/// advance the GATK Utils random stream or the Permutect label generator.
pub trait ShuffleSource {
    fn nextInt(&mut self, bound: i32) -> HtsResult<i32>;
}
impl ShuffleSource for Random {
    fn nextInt(&mut self, bound: i32) -> HtsResult<i32> {
        self.nextIntBounded(bound).map_err(|_| {
            exception(
                "java.lang.IllegalArgumentException",
                "bound must be positive",
            )
        })
    }
}

#[allow(clippy::too_many_arguments)]
pub fn getReadVectors(
    site: &SimpleInterval,
    vcAlleles: &[Allele],
    likelihoodAlleles: &[Allele],
    evidence: &[ReadEvidence<'_>],
    refDownsample: i32,
    altDownsample: i32,
    altDownsampleMap: &HashMap<Allele, i32>,
    mode: PermutectDatasetMode,
    readGroupIndices: &HashMap<String, i32>,
    random: &mut impl ShuffleSource,
    mut warn: impl FnMut(&str),
) -> HtsResult<Vec<Vec<ReadVector>>> {
    let mut readsByAllele = vec![Vec::<&ReadEvidence<'_>>::new(); likelihoodAlleles.len()];
    for read in evidence {
        // BestAllele.isInformative uses the log10 threshold even for
        // natural-log matrices. NaN and equality are non-informative.
        if read.confidence > 0.2 {
            let slot = read
                .allele
                .and_then(|i| readsByAllele.get_mut(i))
                .ok_or_else(|| {
                    exception(
                        "java.lang.NullPointerException",
                        "Informative read without a best allele",
                    )
                })?;
            slot.push(read);
        }
    }
    if !likelihoodAlleles.iter().any(Allele::isReference) {
        return Err(exception(
            "java.util.NoSuchElementException",
            "No value present",
        ));
    }
    // Downsample in likelihood order. The output may put these same
    // alleles in a different order or omit some of them entirely.
    for (allele, reads) in likelihoodAlleles.iter().zip(&mut readsByAllele) {
        let limit = if allele.isReference() {
            refDownsample
        } else {
            altDownsampleMap
                .get(allele)
                .copied()
                .unwrap_or(altDownsample)
        };
        if reads.len() as i32 > limit {
            for bound in (2..=reads.len()).rev() {
                let index = random.nextInt(bound as i32)?;
                if index < 0 || index as usize >= bound {
                    return Err(exception(
                        "java.lang.IndexOutOfBoundsException",
                        format!("Index {index} out of bounds for length {bound}"),
                    ));
                }
                reads.swap(bound - 1, index as usize);
            }
            if limit < 0 {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!("fromIndex(0) > toIndex({limit})"),
                ));
            }
            reads.truncate(limit as usize);
        }
    }
    vcAlleles
        .iter()
        .map(|allele| {
            let i = likelihoodAlleles
                .iter()
                .position(|a| a == allele)
                .ok_or_else(|| {
                    exception(
                        "java.lang.NullPointerException",
                        "Missing likelihood allele",
                    )
                })?;
            readsByAllele[i]
                .iter()
                .map(|e| {
                    featurize(
                        e.read,
                        site,
                        e.bestHaplotype,
                        mode,
                        readGroupIndices,
                        &mut warn,
                    )
                })
                .collect()
        })
        .collect()
}

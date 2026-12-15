//! Corresponds to the alignment projection in GATK 4.7.0.0 AlignmentUtils.
#![allow(non_snake_case)]

use crate::cigar_utils::{countRefBasesAndSoftClips, CigarElement};
use std::borrow::Cow;
use std::fmt;

pub const GAP_CHARACTER: u8 = b'-';
pub type AlignedBases<'a> = (Cow<'a, [u8]>, Cow<'a, [u8]>);

#[derive(Debug, Eq, PartialEq)]
pub enum AlignmentError {
    IllegalArgument(String),
    NegativeArraySize(i32),
    ArrayIndexOutOfBounds(String),
    OutOfMemory,
}

impl fmt::Display for AlignmentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::IllegalArgument(message) | Self::ArrayIndexOutOfBounds(message) => {
                f.write_str(message)
            }
            Self::NegativeArraySize(size) => write!(f, "{size}"),
            Self::OutOfMemory => f.write_str("Java heap space"),
        }
    }
}

impl std::error::Error for AlignmentError {}

pub fn getBasesAndBaseQualitiesAlignedOneToOne<'a>(
    bases: &'a [u8],
    base_qualities: &'a [u8],
    cigar: &[CigarElement],
) -> Result<AlignedBases<'a>, AlignmentError> {
    getBasesAndBaseQualitiesAlignedOneToOneWithPadding(
        bases,
        base_qualities,
        cigar,
        GAP_CHARACTER,
        0,
    )
}

/// Corresponds to the overload accepting basePadCharacter and qualityPadCharacter.
pub fn getBasesAndBaseQualitiesAlignedOneToOneWithPadding<'a>(
    bases: &'a [u8],
    base_qualities: &'a [u8],
    cigar: &[CigarElement],
    base_pad_character: u8,
    quality_pad_character: u8,
) -> Result<AlignedBases<'a>, AlignmentError> {
    if !cigar
        .iter()
        .any(|element| matches!(element.operator, b'I' | b'D'))
    {
        return Ok((Cow::Borrowed(bases), Cow::Borrowed(base_qualities)));
    }
    let size = countRefBasesAndSoftClips(cigar, 0, cigar.len() as i32)?;
    if size < 0 {
        return Err(AlignmentError::NegativeArraySize(size));
    }
    let mut padded_bases = zeroed_array(size as usize)?;
    let mut padded_qualities = zeroed_array(size as usize)?;
    let mut literal_pos: i32 = 0;
    let mut padded_pos: i32 = 0;
    for element in cigar {
        let length = element.length;
        if element.consumes_read_bases {
            if element.consumes_reference_bases {
                arraycopy(bases, literal_pos, &mut padded_bases, padded_pos, length)?;
                arraycopy(
                    base_qualities,
                    literal_pos,
                    &mut padded_qualities,
                    padded_pos,
                    length,
                )?;
                padded_pos = padded_pos.wrapping_add(length);
            }
            literal_pos = literal_pos.wrapping_add(length);
        } else if element.consumes_reference_bases {
            for _ in 0..length {
                let index = padded_pos as usize;
                if index >= padded_bases.len() {
                    return Err(AlignmentError::ArrayIndexOutOfBounds(format!(
                        "Index {padded_pos} out of bounds for length {size}"
                    )));
                }
                padded_bases[index] = base_pad_character;
                padded_qualities[index] = quality_pad_character;
                padded_pos = padded_pos.wrapping_add(1);
            }
        }
    }
    Ok((Cow::Owned(padded_bases), Cow::Owned(padded_qualities)))
}

fn zeroed_array(size: usize) -> Result<Vec<u8>, AlignmentError> {
    let mut bytes = Vec::new();
    bytes
        .try_reserve_exact(size)
        .map_err(|_| AlignmentError::OutOfMemory)?;
    bytes.resize(size, 0);
    Ok(bytes)
}

fn arraycopy(
    source: &[u8],
    src: i32,
    destination: &mut [u8],
    dst: i32,
    length: i32,
) -> Result<(), AlignmentError> {
    let source_end = i64::from(src) + i64::from(length);
    let dest_end = i64::from(dst) + i64::from(length);
    let error = if src < 0 {
        Some(format!(
            "source index {src} out of bounds for byte[{}]",
            source.len()
        ))
    } else if dst < 0 {
        Some(format!(
            "destination index {dst} out of bounds for byte[{}]",
            destination.len()
        ))
    } else if length < 0 {
        Some(format!("length {length} is negative"))
    } else if source_end > source.len() as i64 {
        Some(format!(
            "last source index {source_end} out of bounds for byte[{}]",
            source.len()
        ))
    } else if dest_end > destination.len() as i64 {
        Some(format!(
            "last destination index {dest_end} out of bounds for byte[{}]",
            destination.len()
        ))
    } else {
        None
    };
    if let Some(message) = error {
        return Err(AlignmentError::ArrayIndexOutOfBounds(format!(
            "arraycopy: {message}"
        )));
    }
    destination[dst as usize..dest_end as usize]
        .copy_from_slice(&source[src as usize..source_end as usize]);
    Ok(())
}

/// Shifts half-open allele ranges in place, matching AlignmentUtils.normalizeAlleles.
pub fn normalizeAlleles(
    sequences: &[Vec<u8>],
    bounds: &mut [std::ops::Range<i32>],
    maxShift: i32,
    trim: bool,
) -> Result<(i32, i32), AlignmentError> {
    if sequences.is_empty() {
        return Err(AlignmentError::IllegalArgument(
            "The collection is empty: collection must not be null or empty.".into(),
        ));
    }
    if sequences.len() != bounds.len() {
        return Err(AlignmentError::IllegalArgument(
            "Must have one initial allele range per sequence".into(),
        ));
    }
    if bounds.iter().any(|r| r.start < maxShift) {
        return Err(AlignmentError::IllegalArgument(
            "maxShift goes past the start of a sequence".into(),
        ));
    }
    fn same_base(
        sequences: &[Vec<u8>],
        bounds: &[std::ops::Range<i32>],
        position: impl Fn(&std::ops::Range<i32>) -> i32,
    ) -> Result<bool, AlignmentError> {
        let mut first = None;
        for (sequence, bound) in sequences.iter().zip(bounds) {
            let index = position(bound);
            let base = sequence.get(index as usize).ok_or_else(|| {
                AlignmentError::ArrayIndexOutOfBounds(format!(
                    "Index {index} out of bounds for length {}",
                    sequence.len()
                ))
            })?;
            if first.is_some_and(|b| b != *base) {
                return Ok(false);
            }
            first = Some(*base);
        }
        Ok(true)
    }
    let mut startShift = 0;
    let mut endShift = 0;
    let mut minSize = bounds.iter().map(|r| r.end - r.start).min().unwrap_or(0);
    while trim && minSize > 0 && same_base(sequences, bounds, |b| b.end - 1)? {
        for bound in &mut *bounds {
            bound.end -= 1;
        }
        minSize -= 1;
        endShift += 1;
    }
    while trim && minSize > 0 && same_base(sequences, bounds, |b| b.start)? {
        for bound in &mut *bounds {
            bound.start += 1;
        }
        minSize -= 1;
        startShift -= 1;
    }
    while startShift < maxShift
        && same_base(sequences, bounds, |b| b.start - 1)?
        && same_base(sequences, bounds, |b| b.end - 1)?
    {
        for bound in &mut *bounds {
            bound.start -= 1;
            bound.end -= 1;
        }
        startShift += 1;
        endShift += 1;
    }
    Ok((startShift, endShift))
}

/// Count strictly higher-quality soft-clipped bases in read coordinates.
pub fn countHighQualitySoftClips<R: crate::pileup_element::PileupReadQualities + ?Sized>(
    read: &R,
    qualThreshold: i8,
) -> Result<i32, AlignmentError> {
    if qualThreshold < 0 {
        return Err(AlignmentError::IllegalArgument(
            "Expected qualThreshold to be positive".into(),
        ));
    }
    let bounds = |e: crate::pileup_element::CigarIndexError| {
        AlignmentError::ArrayIndexOutOfBounds(e.to_string())
    };
    let mut count = 0;
    let mut pos = 0i32;
    for i in 0..read.numCigarElements() {
        let elem = read.getCigarElement(i).map_err(bounds)?;
        if elem.operator == b'S' {
            for _ in 0..elem.length {
                if read.getBaseQuality(pos).map_err(bounds)? > qualThreshold {
                    count += 1;
                }
                pos = pos.wrapping_add(1);
            }
        } else if elem.consumes_read_bases {
            pos = pos.wrapping_add(elem.length);
        }
    }
    Ok(count)
}

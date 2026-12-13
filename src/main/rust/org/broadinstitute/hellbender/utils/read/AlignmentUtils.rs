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

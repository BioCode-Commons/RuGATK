//! The CIGAR position and neighbouring-indel accessors of GATK 4.7.0.0 PileupElement.
#![allow(non_snake_case)]

use crate::cigar_utils::CigarElement;
use std::fmt;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct CigarIndexError {
    pub index: i32,
    pub size: usize,
}

impl fmt::Display for CigarIndexError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "Index {} out of bounds for length {}",
            self.index, self.size
        )
    }
}

impl std::error::Error for CigarIndexError {}

/// The GATKRead operations used by PileupElement's CIGAR accessors.
pub trait PileupRead {
    fn numCigarElements(&self) -> i32;
    fn getCigarElement(&self, index: i32) -> Result<&CigarElement, CigarIndexError>;
}

impl PileupRead for [CigarElement] {
    fn numCigarElements(&self) -> i32 {
        self.len() as i32
    }

    fn getCigarElement(&self, index: i32) -> Result<&CigarElement, CigarIndexError> {
        self.get(index as usize).ok_or(CigarIndexError {
            index,
            size: self.len(),
        })
    }
}

#[derive(Clone, Copy)]
enum Direction {
    Prev = -1,
    Next = 1,
}

pub struct PileupElement<'a, R: PileupRead + ?Sized = [CigarElement]> {
    read: &'a R,
    offset: i32,
    current_cigar_element: &'a CigarElement,
    current_cigar_offset: i32,
    offset_in_current_cigar: i32,
    // The immutable locus iterator has already checked these two bytes
    // at this offset. Other pileups still read from the underlying record.
    alignedBase: Option<(u8, i8)>,
}

impl<'a, R: PileupRead + ?Sized> PileupElement<'a, R> {
    pub fn new(
        read: &'a R,
        base_offset: i32,
        current_element: &'a CigarElement,
        current_cigar_offset: i32,
        offset_in_current_cigar: i32,
    ) -> Self {
        Self {
            read,
            offset: base_offset,
            current_cigar_element: current_element,
            current_cigar_offset,
            offset_in_current_cigar,
            alignedBase: None,
        }
    }

    pub fn getRead(&self) -> &'a R {
        self.read
    }
    pub fn getOffset(&self) -> i32 {
        self.offset
    }
    pub fn getCurrentCigarElement(&self) -> &'a CigarElement {
        self.current_cigar_element
    }
    pub fn getCurrentCigarOffset(&self) -> i32 {
        self.current_cigar_offset
    }
    pub fn getOffsetInCurrentCigar(&self) -> i32 {
        self.offset_in_current_cigar
    }

    pub fn isDeletion(&self) -> bool {
        self.current_cigar_element.operator == b'D'
    }
    pub fn atEndOfCurrentCigar(&self) -> bool {
        self.offset_in_current_cigar == self.current_cigar_element.length.wrapping_sub(1)
    }
    pub fn atStartOfCurrentCigar(&self) -> bool {
        self.offset_in_current_cigar == 0
    }

    pub fn isBeforeDeletionStart(&self) -> Result<bool, CigarIndexError> {
        Ok(!self.isDeletion()
            && self.atEndOfCurrentCigar()
            && self
                .getNextOnGenomeCigarElement()?
                .is_some_and(|e| e.operator == b'D'))
    }
    pub fn isAfterDeletionEnd(&self) -> Result<bool, CigarIndexError> {
        Ok(!self.isDeletion()
            && self.atStartOfCurrentCigar()
            && self
                .getPreviousOnGenomeCigarElement()?
                .is_some_and(|e| e.operator == b'D'))
    }

    pub fn getPreviousOnGenomeCigarElement(
        &self,
    ) -> Result<Option<&CigarElement>, CigarIndexError> {
        self.getNearestOnGenomeCigarElement(Direction::Prev)
    }
    pub fn getNextOnGenomeCigarElement(&self) -> Result<Option<&CigarElement>, CigarIndexError> {
        self.getNearestOnGenomeCigarElement(Direction::Next)
    }
    fn getNearestOnGenomeCigarElement(
        &self,
        direction: Direction,
    ) -> Result<Option<&CigarElement>, CigarIndexError> {
        let increment = direction as i32;
        let n = self.read.numCigarElements();
        let mut i = self.current_cigar_offset.wrapping_add(increment);
        while i >= 0 && i < n {
            let e = self.read.getCigarElement(i)?;
            if matches!(e.operator, b'M' | b'=' | b'X' | b'D') {
                return Ok(Some(e));
            }
            i = i.wrapping_add(increment);
        }
        Ok(None)
    }

    fn getAdjacentOperator(&self, direction: Direction) -> Result<Option<u8>, CigarIndexError> {
        let i = self.current_cigar_offset.wrapping_add(direction as i32);
        if i < 0 || i >= self.read.numCigarElements() {
            return Ok(None);
        }
        Ok(Some(self.read.getCigarElement(i)?.operator))
    }
    fn isImmediatelyAfter(&self, op: u8) -> Result<bool, CigarIndexError> {
        Ok(self.atStartOfCurrentCigar() && self.getAdjacentOperator(Direction::Prev)? == Some(op))
    }
    fn isImmediatelyBefore(&self, op: u8) -> Result<bool, CigarIndexError> {
        Ok(self.atEndOfCurrentCigar() && self.getAdjacentOperator(Direction::Next)? == Some(op))
    }
    /// Match the Java getNextIndelCigarElement precedence. An insertion
    /// between this base and the next deletion does not hide that deletion.
    pub fn getLengthOfImmediatelyFollowingIndel(&self) -> Result<i32, CigarIndexError> {
        if !self.atEndOfCurrentCigar() {
            return Ok(0);
        }
        if !self.isDeletion() {
            if let Some(next) = self.getNextOnGenomeCigarElement()? {
                if next.operator == b'D' {
                    return Ok(next.length);
                }
            }
        }
        let index = self.current_cigar_offset.wrapping_add(1);
        if index >= 0 && index < self.read.numCigarElements() {
            let adjacent = self.read.getCigarElement(index)?;
            if adjacent.operator == b'I' {
                return Ok(adjacent.length);
            }
        }
        Ok(0)
    }

    pub fn isAfterInsertion(&self) -> Result<bool, CigarIndexError> {
        self.isImmediatelyAfter(b'I')
    }
    pub fn isBeforeInsertion(&self) -> Result<bool, CigarIndexError> {
        self.isImmediatelyBefore(b'I')
    }
    pub fn isAfterSoftClip(&self) -> Result<bool, CigarIndexError> {
        self.isImmediatelyAfter(b'S')
    }
    pub fn isBeforeSoftClip(&self) -> Result<bool, CigarIndexError> {
        self.isImmediatelyBefore(b'S')
    }
}

/// GATKRead's base accessor used by PileupElement.getBase.
pub trait PileupReadBases: PileupRead {
    fn getBase(&self, offset: i32) -> Result<u8, CigarIndexError>;
}
impl<R: PileupReadBases + ?Sized> PileupElement<'_, R> {
    pub fn getBase(&self) -> Result<u8, CigarIndexError> {
        if self.isDeletion() {
            Ok(b'D')
        } else if let Some((base, _)) = self.alignedBase {
            Ok(base)
        } else {
            self.read.getBase(self.offset)
        }
    }

    /// getNextIndelCigarElement checks the following deletion before an
    /// intervening insertion. Arrays.copyOfRange pads a short tail with zeros.
    pub fn getBasesOfImmediatelyFollowingInsertion(&self) -> Result<Option<String>, CigarIndexError> {
        if self.isBeforeDeletionStart()? || !self.isBeforeInsertion()? {
            return Ok(None);
        }
        let element = self.read.getCigarElement(self.current_cigar_offset.wrapping_add(1))?;
        let first = self.offset.wrapping_add(1);
        let mut bases = Vec::with_capacity((element.length as usize).min(256));
        for i in 0..element.length {
            match self.read.getBase(first.wrapping_add(i)) {
                Ok(base) => bases.push(base),
                Err(err) if first >= 0 && (first as usize) <= err.size && err.index >= 0
                    && (err.index as usize) >= err.size => {
                    bases.resize(element.length as usize, 0);
                    break;
                }
                Err(err) => return Err(err),
            }
        }
        Ok(Some(match String::from_utf8(bases) {
            Ok(s) => s,
            Err(e) => String::from_utf8_lossy(e.as_bytes()).into_owned(),
        }))
    }
}
/// Base qualities are signed Java bytes, including the deletion sentinel.
pub trait PileupReadQualities: PileupRead {
    fn getBaseQuality(&self, offset: i32) -> Result<i8, CigarIndexError>;
}
impl<R: PileupReadQualities + ?Sized> PileupElement<'_, R> {
    pub const DELETION_QUAL: i8 = 16;
    pub fn getQual(&self) -> Result<i8, CigarIndexError> {
        if self.isDeletion() {
            Ok(Self::DELETION_QUAL)
        } else if let Some((_, quality)) = self.alignedBase {
            Ok(quality)
        } else {
            self.read.getBaseQuality(self.offset)
        }
    }
}
impl PileupElement<'_, crate::locus_read_native::LocusRead<'static, ()>> {
    pub(crate) fn withAlignedBase(mut self, base: u8, quality: u8) -> Self {
        self.alignedBase = Some((base, quality as i8));
        self
    }
}
impl<R: PileupRead + ?Sized> Copy for PileupElement<'_, R> {}
impl<R: PileupRead + ?Sized> Clone for PileupElement<'_, R> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<R: PileupRead + ?Sized> PileupElement<'_, R> {
    pub fn isNextToSoftClip(&self) -> Result<bool, CigarIndexError> {
        Ok(self.isAfterSoftClip()? || self.isBeforeSoftClip()?)
    }
}

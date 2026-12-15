//! Base counting for the mapped reads overlapping a locus.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleBaseToBaseIndex,
    pileup_element::{CigarIndexError, PileupElement, PileupReadBases},
};

/// Accumulate one non-deletion base using the pinned unsigned-byte GATK mapping.
pub fn countBase(counts: &mut [i32; 4], base: u8) {
    let index = simpleBaseToBaseIndex(base);
    if index != -1 {
        counts[index as usize] = counts[index as usize].wrapping_add(1);
    }
}

pub struct ReadPileup<'a, R: PileupReadBases + ?Sized> {
    elements: &'a [PileupElement<'a, R>],
}
impl<'a, R: PileupReadBases + ?Sized> ReadPileup<'a, R> {
    pub fn new(elements: &'a [PileupElement<'a, R>]) -> Self {
        Self { elements }
    }
    pub fn getBaseCounts(&self) -> Result<[i32; 4], CigarIndexError> {
        let mut counts = [0i32; 4];
        for pile in self.elements {
            if !pile.isDeletion() {
                countBase(&mut counts, pile.getBase()?);
            }
        }
        Ok(counts)
    }
}
impl<'a, R: PileupReadBases + ?Sized> ReadPileup<'a, R> {
    pub fn elements(&self) -> &'a [PileupElement<'a, R>] {
        self.elements
    }
    pub fn makeFilteredPileup(
        &self,
        mut filter: impl FnMut(&PileupElement<R>) -> Result<bool, CigarIndexError>,
    ) -> Result<Vec<PileupElement<'a, R>>, CigarIndexError> {
        let mut result = Vec::new();
        for pe in self.elements {
            if filter(pe)? {
                result.push(*pe);
            }
        }
        Ok(result)
    }
    pub fn getNumberOfElements(
        &self,
        mut filter: impl FnMut(&PileupElement<R>) -> Result<bool, CigarIndexError>,
    ) -> Result<i32, CigarIndexError> {
        let mut total = 0i32;
        for pe in self.elements {
            if filter(pe)? {
                total = total.wrapping_add(1);
            }
        }
        Ok(total)
    }
}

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

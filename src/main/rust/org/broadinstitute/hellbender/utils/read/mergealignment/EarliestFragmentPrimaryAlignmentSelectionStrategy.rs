#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hits_for_insert::HitsForInsert,
    primary_alignment_selection_strategy::{
        pickIndex, requireHits, PrimaryAlignmentSelectionStrategy,
    },
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::util::random::Random;
pub struct EarliestFragmentPrimaryAlignmentSelectionStrategy {
    random: Random,
}
impl EarliestFragmentPrimaryAlignmentSelectionStrategy {
    pub fn new() -> Self {
        Self {
            random: Random::new(1),
        }
    }
    pub fn getIndexOfFirstAlignedBase(rec: &SAMRecord) -> HtsResult<i32> {
        let blocks = rec
            .getAlignmentBlocks()
            .map_err(crate::queryname_sam::sam_error)?;
        let neg = rec.getReadNegativeStrandFlag();
        let b = if neg { blocks.last() } else { blocks.first() }.ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                format!(
                    "Index {} out of bounds for length 0",
                    if neg { -1 } else { 0 }
                ),
            )
        })?;
        Ok(if neg {
            rec.getReadLength()
                .wrapping_sub(b.getReadStart().wrapping_add(b.getLength()).wrapping_sub(1))
                .wrapping_add(1)
        } else {
            b.getReadStart()
        })
    }
}
impl Default for EarliestFragmentPrimaryAlignmentSelectionStrategy {
    fn default() -> Self {
        Self::new()
    }
}
impl PrimaryAlignmentSelectionStrategy for EarliestFragmentPrimaryAlignmentSelectionStrategy {
    fn pickPrimaryAlignment(&mut self, hits: &mut HitsForInsert) -> HtsResult<()> {
        requireHits(hits)?;
        let mut earliest = Vec::new();
        let mut position = i32::MAX;
        let mut best = -1;
        for i in 0..hits.numHits() {
            let r = hits.getFragment(i)?;
            if r.getReadUnmappedFlag() {
                continue;
            }
            let p = Self::getIndexOfFirstAlignedBase(r)?;
            let q = r.getMappingQuality();
            if p < position || (p == position && q > best) {
                earliest.clear();
                position = p;
                best = q;
            }
            if p == position && q == best {
                earliest.push(i)
            }
        }
        let j = if earliest.len() == 1 {
            0
        } else {
            pickIndex(&mut self.random, earliest.len())?
        };
        hits.setPrimaryAlignment(earliest[j] as i32)
    }
}

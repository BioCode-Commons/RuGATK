#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hits_for_insert::HitsForInsert,
    primary_alignment_selection_strategy::{
        pickIndex, requireHits, PrimaryAlignmentSelectionStrategy,
    },
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMUtils};
use rupicard_jdk::java::util::random::Random;
pub struct BestMapqPrimaryAlignmentSelectionStrategy {
    random: Random,
}
impl BestMapqPrimaryAlignmentSelectionStrategy {
    pub fn new() -> Self {
        Self {
            random: Random::new(1),
        }
    }
}
impl Default for BestMapqPrimaryAlignmentSelectionStrategy {
    fn default() -> Self {
        Self::new()
    }
}
impl PrimaryAlignmentSelectionStrategy for BestMapqPrimaryAlignmentSelectionStrategy {
    fn pickPrimaryAlignment(&mut self, hits: &mut HitsForInsert) -> HtsResult<()> {
        use crate::hits_for_insert::NumPrimaryAlignmentState::*;
        requireHits(hits)?;
        hits.coordinateByHitIndex()?;
        let left = hits.tallyPrimaryAlignments(true);
        let right = hits.tallyPrimaryAlignments(false);
        if (left == NONE && right == NONE) || left == MORE_THAN_ONE || right == MORE_THAN_ONE {
            let mut indices = Vec::new();
            let mut best = -1;
            for i in 0..hits.numHits() {
                let score = SAMUtils::combineMapqs(
                    hits.getFirstOfPair(i)
                        .map_or(0, SAMRecord::getMappingQuality),
                    hits.getSecondOfPair(i)
                        .map_or(0, SAMRecord::getMappingQuality),
                );
                if score > best {
                    best = score;
                    indices.clear();
                }
                if score == best {
                    indices.push(i);
                }
            }
            let idx = match indices.len() {
                0 => {
                    return Err(exception(
                        "java.lang.IllegalStateException",
                        "Never found a best MAPQ -- should never happen",
                    ))
                }
                1 => indices[0],
                n => indices[pickIndex(&mut self.random, n)?],
            };
            hits.setPrimaryAlignment(idx as i32)?;
        }
        Ok(())
    }
}

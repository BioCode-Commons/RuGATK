#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hits_for_insert::HitsForInsert,
    primary_alignment_selection_strategy::{pickIndex, PrimaryAlignmentSelectionStrategy},
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMUtils};
use rupicard_jdk::java::util::random::Random;
pub struct MostDistantPrimaryAlignmentSelectionStrategy {
    random: Random,
}
impl MostDistantPrimaryAlignmentSelectionStrategy {
    pub fn new() -> Self {
        Self {
            random: Random::new(1),
        }
    }
}
impl Default for MostDistantPrimaryAlignmentSelectionStrategy {
    fn default() -> Self {
        Self::new()
    }
}
impl PrimaryAlignmentSelectionStrategy for MostDistantPrimaryAlignmentSelectionStrategy {
    fn pickPrimaryAlignment(&mut self, hits: &mut HitsForInsert) -> HtsResult<()> {
        use crate::queryname_sam::sam_error;
        use std::collections::HashMap;
        let first = &hits.firstOfPairOrFragment;
        let second = &hits.secondOfPair;
        let mut by_sequence: HashMap<i32, Vec<usize>> = HashMap::new();
        let mut left = BestEndAlignmentsAccumulator::new();
        let mut right = BestEndAlignmentsAccumulator::new();
        let mut pairs = BestPairAlignmentsAccumulator::new();
        for (i, r) in first.iter().enumerate() {
            let r = mappedRecord(r)?;
            left.considerBest(i, r);
            by_sequence
                .entry(r.getReferenceIndex().map_err(sam_error)?)
                .or_default()
                .push(i);
        }
        for (j, r) in second.iter().enumerate() {
            let r = mappedRecord(r)?;
            right.considerBest(j, r);
            if let Some(candidates) = by_sequence.get(&r.getReferenceIndex().map_err(sam_error)?) {
                for &i in candidates {
                    pairs.considerBest(i, j, mappedRecord(&first[i])?, r)?;
                }
            }
        }
        let (l, r) = if pairs.bestDistance != -1 {
            let (i, j) = pairs.indices[pickIndex(&mut self.random, pairs.indices.len())?];
            (Some(i), Some(j))
        } else {
            (
                left.choose(&mut self.random)?,
                right.choose(&mut self.random)?,
            )
        };
        if first.is_empty() != l.is_none() || second.is_empty() != r.is_none() {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Should not happen",
            ));
        }
        // Moving the chosen record to the front must preserve all other records' order.
        if let Some(i) = l {
            hits.firstOfPairOrFragment[..=i].rotate_right(1)
        }
        if let Some(i) = r {
            hits.secondOfPair[..=i].rotate_right(1)
        }
        hits.setPrimaryAlignment(0)?;
        hits.staggerSecondaryAlignments();
        Ok(())
    }
}
fn mappedRecord(r: &Option<SAMRecord>) -> HtsResult<&SAMRecord> {
    let r = r
        .as_ref()
        .ok_or_else(|| exception("java.lang.NullPointerException", "Missing alignment"))?;
    if r.getReadUnmappedFlag() {
        return Err(exception("java.lang.IllegalStateException", ""));
    }
    Ok(r)
}
struct BestEndAlignmentsAccumulator {
    bestMapq: i32,
    indices: Vec<usize>,
}
impl BestEndAlignmentsAccumulator {
    fn new() -> Self {
        Self {
            bestMapq: -1,
            indices: Vec::new(),
        }
    }
    fn considerBest(&mut self, i: usize, r: &SAMRecord) {
        let q = r.getMappingQuality();
        let c = if self.bestMapq == -1 {
            -1
        } else {
            SAMUtils::compareMapqs(self.bestMapq, q)
        };
        if c < 0 {
            self.bestMapq = q;
            self.indices.clear();
        }
        if c <= 0 {
            self.indices.push(i)
        }
    }
    fn choose(&self, rng: &mut Random) -> HtsResult<Option<usize>> {
        if self.bestMapq == -1 {
            return Ok(None);
        }
        Ok(Some(self.indices[pickIndex(rng, self.indices.len())?]))
    }
}
struct BestPairAlignmentsAccumulator {
    bestDistance: i32,
    bestPairMapq: i32,
    indices: Vec<(usize, usize)>,
}
impl BestPairAlignmentsAccumulator {
    fn new() -> Self {
        Self {
            bestDistance: -1,
            bestPairMapq: -1,
            indices: Vec::new(),
        }
    }
    fn considerBest(&mut self, i: usize, j: usize, a: &SAMRecord, b: &SAMRecord) -> HtsResult<()> {
        let q = SAMUtils::combineMapqs(a.getMappingQuality(), b.getMappingQuality());
        let start = a.getAlignmentStart().min(b.getAlignmentStart());
        let end = a
            .getAlignmentEnd()
            .map_err(crate::queryname_sam::sam_error)?
            .max(
                b.getAlignmentEnd()
                    .map_err(crate::queryname_sam::sam_error)?,
            );
        let d = end.wrapping_sub(start).wrapping_add(1);
        if (d, q) > (self.bestDistance, self.bestPairMapq) {
            self.bestDistance = d;
            self.bestPairMapq = q;
            self.indices.clear();
        }
        if (d, q) == (self.bestDistance, self.bestPairMapq) {
            self.indices.push((i, j))
        }
        Ok(())
    }
}

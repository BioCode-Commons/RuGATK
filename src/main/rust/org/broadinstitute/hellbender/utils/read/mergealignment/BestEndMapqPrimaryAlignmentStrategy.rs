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
pub struct BestEndMapqPrimaryAlignmentStrategy {
    random: Random,
}
impl BestEndMapqPrimaryAlignmentStrategy {
    pub fn new() -> Self {
        Self {
            random: Random::new(1),
        }
    }
    fn randomlySelectPrimaryFromBest(
        &mut self,
        records: &mut [Option<SAMRecord>],
    ) -> HtsResult<()> {
        let Some(first) = records.first() else {
            return Ok(());
        };
        let best = first
            .as_ref()
            .ok_or_else(|| exception("java.lang.NullPointerException", "Missing best alignment"))?
            .getMappingQuality();
        let count = records
            .iter()
            .take_while(|x| x.as_ref().is_some_and(|x| x.getMappingQuality() == best))
            .count();
        // Java consumes a draw even for a unique maximum.
        let idx = pickIndex(&mut self.random, count)?;
        records.swap(0, idx);
        Ok(())
    }
}
impl Default for BestEndMapqPrimaryAlignmentStrategy {
    fn default() -> Self {
        Self::new()
    }
}
impl PrimaryAlignmentSelectionStrategy for BestEndMapqPrimaryAlignmentStrategy {
    fn pickPrimaryAlignment(&mut self, hits: &mut HitsForInsert) -> HtsResult<()> {
        requireHits(hits)?;
        for records in [&mut hits.firstOfPairOrFragment, &mut hits.secondOfPair] {
            if records.len() > 1 && records.iter().any(Option::is_none) {
                return Err(exception(
                    "java.lang.NullPointerException",
                    "Missing record while comparing mapping qualities",
                ));
            }
            records.sort_by(|a, b| {
                let (Some(a), Some(b)) = (a.as_ref(), b.as_ref()) else {
                    return std::cmp::Ordering::Equal;
                };
                a.getReadUnmappedFlag()
                    .cmp(&b.getReadUnmappedFlag())
                    .then_with(|| {
                        if a.getReadUnmappedFlag() {
                            std::cmp::Ordering::Equal
                        } else {
                            0.cmp(&SAMUtils::compareMapqs(
                                a.getMappingQuality(),
                                b.getMappingQuality(),
                            ))
                        }
                    })
            });
        }
        self.randomlySelectPrimaryFromBest(&mut hits.firstOfPairOrFragment)?;
        self.randomlySelectPrimaryFromBest(&mut hits.secondOfPair)?;
        hits.setPrimaryAlignment(0)?;
        if hits.isPaired()? {
            hits.staggerSecondaryAlignments();
        }
        Ok(())
    }
}

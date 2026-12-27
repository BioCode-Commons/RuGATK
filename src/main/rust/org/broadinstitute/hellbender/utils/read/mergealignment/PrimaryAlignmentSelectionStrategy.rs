#![allow(non_snake_case)]
use crate::{failure::HtsResult, hits_for_insert::HitsForInsert, queryname_sam::exception};
use rupicard_jdk::java::util::random::Random;
pub trait PrimaryAlignmentSelectionStrategy {
    fn pickPrimaryAlignment(&mut self, hitsForInsert: &mut HitsForInsert) -> HtsResult<()>;
}
pub(crate) fn pickIndex(rng: &mut Random, len: usize) -> HtsResult<usize> {
    rng.nextIntBounded(len as i32)
        .map(|x| x as usize)
        .map_err(|e| exception(e.class, e.message.unwrap_or_default()))
}
pub(crate) fn requireHits(hits: &HitsForInsert) -> HtsResult<()> {
    if hits.numHits() == 0 {
        Err(exception(
            "java.lang.IllegalArgumentException",
            "No alignments to pick from",
        ))
    } else {
        Ok(())
    }
}

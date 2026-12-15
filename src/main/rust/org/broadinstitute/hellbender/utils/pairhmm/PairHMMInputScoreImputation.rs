//! Each request returns an independent penalty array, as in the Java interface.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;

pub trait PairHMMInputScoreImputation {
    fn delOpenPenalties(&mut self) -> HtsResult<Vec<u8>>;
    fn insOpenPenalties(&mut self) -> HtsResult<Vec<u8>>;
    fn gapContinuationPenalties(&mut self) -> HtsResult<Vec<u8>>;

    /// Materialize in PairHMM.computeLog10Likelihoods order.
    #[cfg(feature = "jdk-math")]
    fn penalties(&mut self) -> HtsResult<Penalties> {
        Ok(Penalties {
            insertion: self.insOpenPenalties()?,
            deletion: self.delOpenPenalties()?,
            gap_continuation: self.gapContinuationPenalties()?,
        })
    }
}

#[cfg(feature = "jdk-math")]
pub struct Penalties {
    insertion: Vec<u8>,
    deletion: Vec<u8>,
    gap_continuation: Vec<u8>,
}

#[cfg(feature = "jdk-math")]
impl Penalties {
    pub fn qualities<'a>(&'a self, base: &'a [u8]) -> crate::pairhmm::Qualities<'a> {
        crate::pairhmm::Qualities {
            base,
            insertion: &self.insertion,
            deletion: &self.deletion,
            gap_continuation: &self.gap_continuation,
        }
    }
}

//! Push / pull contract for sampling reads using the caller's RNG.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use rupicard_jdk::java::util::random::Random;
pub trait PushPullTransformer<T> {
    fn submit(&mut self, item: T, random: &mut Random) -> HtsResult<()>;
    fn hasFinalizedItems(&self) -> bool;
    fn signalEndOfInput(&mut self) -> HtsResult<()>;
    fn consumeFinalizedItems(&mut self) -> Vec<T>;
}

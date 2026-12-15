//! Keep reads independently by comparing an integer draw to the truncated fraction.
#![allow(non_snake_case)]
use crate::{
    downsampler::{Downsampler, DownsamplerStats},
    instance_method::invoke,
    reads_downsampler::{ReadsDownsampler, SamplingRead},
    reference_types::{Failure, HtsResult},
    utils::getRandomGenerator,
};
use jni::JNIEnv;
const RANDOM_POOL_SIZE: i32 = 10000;
pub struct FractionalDownsampler<R> {
    selectedReads: Vec<R>,
    cutoffForInclusion: i32,
    stats: DownsamplerStats,
}
impl<R> FractionalDownsampler<R> {
    pub fn new(fraction: f64) -> HtsResult<Self> {
        // The two Java comparisons accept NaN, which narrows to zero.
        if !fraction.is_nan() && !(0.0..=1.0).contains(&fraction) {
            return Err(Failure(3,"java.lang.IllegalArgumentException: Fraction of reads to include must be between 0.0 and 1.0, inclusive".into()));
        }
        Ok(Self {
            selectedReads: Vec::new(),
            cutoffForInclusion: (fraction * f64::from(RANDOM_POOL_SIZE)) as i32,
            stats: DownsamplerStats::default(),
        })
    }
}
impl<R: SamplingRead> ReadsDownsampler<R> for FractionalDownsampler<R> {}
impl<R: SamplingRead> Downsampler<R> for FractionalDownsampler<R> {
    fn submit(&mut self, env: &mut JNIEnv, newRead: R) -> HtsResult<()> {
        newRead.nonNull("newRead")?;
        let rng = getRandomGenerator(env)?;
        if invoke!(env, rng, "nextInt", "(I)I", &[RANDOM_POOL_SIZE.into()])?.i()?
            < self.cutoffForInclusion
        {
            self.selectedReads.push(newRead);
        } else {
            self.stats.incrementNumberOfDiscardedItems(1);
        }
        Ok(())
    }
    fn consumeFinalizedItems(&mut self) -> Vec<R> {
        std::mem::take(&mut self.selectedReads)
    }
    fn peekFinalized(&self) -> Option<&R> {
        self.selectedReads.first()
    }
    fn peekPending(&self) -> Option<&R> {
        None
    }
    fn size(&self) -> i32 {
        self.selectedReads.len() as i32
    }
    fn stats(&self) -> &DownsamplerStats {
        &self.stats
    }
    fn stats_mut(&mut self) -> &mut DownsamplerStats {
        &mut self.stats
    }
    fn signalEndOfInput(&mut self) {}
    fn clearItems(&mut self) {
        self.selectedReads = Vec::new();
    }
}

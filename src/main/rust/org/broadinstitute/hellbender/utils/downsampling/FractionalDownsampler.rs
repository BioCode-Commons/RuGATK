//! An independent integer draw per submitted item, including either endpoint.
#![allow(non_snake_case)]

use crate::{
    downsampler::{Downsampler, DownsamplerStats},
    failure::{Failure, HtsResult},
    pass_through_downsampler::PassThroughDownsampler,
    push_pull_transformer_native::{submittedItems, PushPullTransformer},
    reads_downsampler::ReadsDownsampler,
    utils::getRandomGenerator,
};
use rupicard_jdk::java::util::random::Random;

const RANDOM_POOL_SIZE: i32 = 10_000;

pub struct FractionalDownsampler<R> {
    selected: PassThroughDownsampler<R>,
    cutoffForInclusion: i32,
}

impl<R> FractionalDownsampler<R> {
    pub fn new(fraction: f64) -> HtsResult<Self> {
        // The upstream comparisons accept NaN. Both languages narrow it to zero.
        if !fraction.is_nan() && !(0.0..=1.0).contains(&fraction) {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Fraction of reads to include must be between 0.0 and 1.0, inclusive".into()));
        }
        Ok(Self {
            selected: PassThroughDownsampler::new(),
            cutoffForInclusion: (fraction * f64::from(RANDOM_POOL_SIZE)) as i32,
        })
    }

    fn select(&mut self, item: Option<R>, draw: impl FnOnce() -> HtsResult<i32>) -> HtsResult<()> {
        let item = item.ok_or_else(|| Failure(3, "java.lang.IllegalArgumentException: newRead".into()))?;
        if draw()? < self.cutoffForInclusion {
            self.selected.submitChecked(Some(item))
        } else {
            self.selected.stats_mut().incrementNumberOfDiscardedItems(1);
            Ok(())
        }
    }

    /// Standalone callers use the same Utils stream as other GATK consumers.
    pub fn submitShared(&mut self, item: Option<R>) -> HtsResult<()> {
        self.select(item, || getRandomGenerator().nextIntBounded(RANDOM_POOL_SIZE))
    }

    /// Traversals can supply their own stream, as for the other downsamplers.
    pub fn submitChecked(&mut self, item: Option<R>, random: &mut Random) -> HtsResult<()> {
        self.select(item, || {
            random.nextIntBounded(RANDOM_POOL_SIZE).map_err(|e| Failure(3, e.to_string()))
        })
    }

    pub fn submitAllChecked(
        &mut self, items: Option<impl IntoIterator<Item = Option<R>>>, random: &mut Random,
    ) -> HtsResult<()> {
        for item in submittedItems(items)? {
            self.submitChecked(item, random)?;
        }
        Ok(())
    }
}

impl<R> PushPullTransformer<R> for FractionalDownsampler<R> {
    fn submit(&mut self, item: R, random: &mut Random) -> HtsResult<()> {
        self.submitChecked(Some(item), random)
    }
    fn hasFinalizedItems(&self) -> bool { self.selected.hasFinalizedItems() }
    fn consumeFinalizedItems(&mut self) -> Vec<R> { self.selected.consumeFinalizedItems() }
    fn signalEndOfInput(&mut self) -> HtsResult<()> { self.selected.signalEndOfInput() }
}

impl<R> Downsampler<R> for FractionalDownsampler<R> {
    fn hasPendingItems(&self) -> bool { self.selected.hasPendingItems() }
    fn peekFinalized(&self) -> Option<&R> { self.selected.peekFinalized() }
    fn peekPending(&self) -> Option<&R> { self.selected.peekPending() }
    fn size(&self) -> i32 { self.selected.size() }
    fn clearItems(&mut self) { self.selected.clearItems() }
    fn stats(&self) -> &DownsamplerStats { self.selected.stats() }
    fn stats_mut(&mut self) -> &mut DownsamplerStats { self.selected.stats_mut() }
}

impl<R> ReadsDownsampler<R> for FractionalDownsampler<R> {
    fn requiresCoordinateSortOrder(&self) -> bool { self.selected.requiresCoordinateSortOrder() }
    fn signalNoMoreReadsBefore(&mut self, read: Option<&R>) -> HtsResult<()> {
        self.selected.signalNoMoreReadsBefore(read)
    }
}

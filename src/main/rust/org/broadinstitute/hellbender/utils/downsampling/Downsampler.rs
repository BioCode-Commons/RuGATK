//! Common queue and statistics contract. Clearing items and resetting statistics
//! are independent operations.
#![allow(non_snake_case)]

use crate::push_pull_transformer_native::PushPullTransformer;

#[derive(Default)]
pub struct DownsamplerStats {
    numDiscardedItems: i32,
}

impl DownsamplerStats {
    pub fn incrementNumberOfDiscardedItems(&mut self, newlyDiscardedItems: i32) {
        self.numDiscardedItems = self.numDiscardedItems.wrapping_add(newlyDiscardedItems);
    }
}

pub trait Downsampler<T>: PushPullTransformer<T> {
    fn hasPendingItems(&self) -> bool;
    fn peekFinalized(&self) -> Option<&T>;
    fn peekPending(&self) -> Option<&T>;
    fn size(&self) -> i32;
    fn clearItems(&mut self);

    fn stats(&self) -> &DownsamplerStats;
    fn stats_mut(&mut self) -> &mut DownsamplerStats;

    fn getNumberOfDiscardedItems(&self) -> i32 {
        self.stats().numDiscardedItems
    }

    fn resetStats(&mut self) {
        self.stats_mut().numDiscardedItems = 0;
    }
}

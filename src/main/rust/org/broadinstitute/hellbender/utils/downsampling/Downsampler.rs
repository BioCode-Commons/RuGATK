//! Common push and drain interface. Clearing buffered items does not reset statistics.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use jni::JNIEnv;
#[derive(Default)]
pub struct DownsamplerStats {
    numDiscardedItems: i32,
}
impl DownsamplerStats {
    pub(crate) fn incrementNumberOfDiscardedItems(&mut self, n: i32) {
        self.numDiscardedItems = self.numDiscardedItems.wrapping_add(n);
    }
}
pub trait Downsampler<T> {
    fn submit(&mut self, env: &mut JNIEnv, item: T) -> HtsResult<()>;
    fn submitAll(
        &mut self,
        env: &mut JNIEnv,
        items: Option<impl IntoIterator<Item = T>>,
    ) -> HtsResult<()>
    where
        Self: Sized,
    {
        let items = items.ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: submitted items must not be null".into(),
            )
        })?;
        for item in items {
            self.submit(env, item)?;
        }
        Ok(())
    }
    fn hasFinalizedItems(&self) -> bool {
        self.peekFinalized().is_some()
    }
    fn consumeFinalizedItems(&mut self) -> Vec<T>;
    fn hasPendingItems(&self) -> bool {
        self.peekPending().is_some()
    }
    fn peekFinalized(&self) -> Option<&T>;
    fn peekPending(&self) -> Option<&T>;
    fn size(&self) -> i32;
    fn stats(&self) -> &DownsamplerStats;
    fn stats_mut(&mut self) -> &mut DownsamplerStats;
    fn getNumberOfDiscardedItems(&self) -> i32 {
        self.stats().numDiscardedItems
    }
    fn signalEndOfInput(&mut self);
    fn clearItems(&mut self);
    fn resetStats(&mut self) {
        self.stats_mut().numDiscardedItems = 0;
    }
}

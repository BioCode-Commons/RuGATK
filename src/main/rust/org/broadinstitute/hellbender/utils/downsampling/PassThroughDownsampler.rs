//! Return every submitted item in order, with no random draws or pending items.
#![allow(non_snake_case)]

use crate::{
    downsampler::{Downsampler, DownsamplerStats},
    failure::{Failure, HtsResult},
    push_pull_transformer_native::{submittedItems, PushPullTransformer},
    reads_downsampler::ReadsDownsampler,
};
use rupicard_jdk::java::util::random::Random;

pub struct PassThroughDownsampler<R> {
    selectedReads: Vec<R>,
    stats: DownsamplerStats,
}

impl<R> Default for PassThroughDownsampler<R> {
    fn default() -> Self {
        Self {
            selectedReads: Vec::new(),
            stats: DownsamplerStats::default(),
        }
    }
}

impl<R> PassThroughDownsampler<R> {
    pub fn new() -> Self {
        Self::default()
    }

    /// Nullable inputs are checked one at a time, just before insertion.
    pub fn submitChecked(&mut self, newRead: Option<R>) -> HtsResult<()> {
        let read = newRead.ok_or_else(|| {
            Failure(3, "java.lang.IllegalArgumentException: newRead".into())
        })?;
        self.selectedReads.push(read);
        Ok(())
    }

    pub fn submitAllChecked(
        &mut self,
        items: Option<impl IntoIterator<Item = Option<R>>>,
    ) -> HtsResult<()> {
        for item in submittedItems(items)? {
            self.submitChecked(item)?;
        }
        Ok(())
    }
}

impl<R> PushPullTransformer<R> for PassThroughDownsampler<R> {
    fn submit(&mut self, newRead: R, _random: &mut Random) -> HtsResult<()> {
        self.submitChecked(Some(newRead))
    }

    fn hasFinalizedItems(&self) -> bool {
        !self.selectedReads.is_empty()
    }

    fn consumeFinalizedItems(&mut self) -> Vec<R> {
        std::mem::take(&mut self.selectedReads)
    }

    fn signalEndOfInput(&mut self) -> HtsResult<()> {
        // The upstream implementation finalizes each item during submit.
        Ok(())
    }
}

impl<R> Downsampler<R> for PassThroughDownsampler<R> {
    fn hasPendingItems(&self) -> bool {
        false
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

    fn clearItems(&mut self) {
        self.selectedReads = Vec::new();
    }

    fn stats(&self) -> &DownsamplerStats {
        &self.stats
    }

    fn stats_mut(&mut self) -> &mut DownsamplerStats {
        &mut self.stats
    }
}

impl<R> ReadsDownsampler<R> for PassThroughDownsampler<R> {
    fn requiresCoordinateSortOrder(&self) -> bool {
        false
    }

    fn signalNoMoreReadsBefore(&mut self, read: Option<&R>) -> HtsResult<()> {
        read.map(|_| ()).ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            )
        })
    }
}

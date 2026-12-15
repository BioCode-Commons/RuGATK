//! Every incoming read is immediately finalized.
#![allow(non_snake_case)]
use crate::{
    downsampler::{Downsampler, DownsamplerStats},
    reads_downsampler::{ReadsDownsampler, SamplingRead},
    reference_types::HtsResult,
};
use jni::JNIEnv;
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
}
impl<R: SamplingRead> ReadsDownsampler<R> for PassThroughDownsampler<R> {}
impl<R: SamplingRead> Downsampler<R> for PassThroughDownsampler<R> {
    fn submit(&mut self, _env: &mut JNIEnv, newRead: R) -> HtsResult<()> {
        newRead.nonNull("newRead")?;
        self.selectedReads.push(newRead);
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

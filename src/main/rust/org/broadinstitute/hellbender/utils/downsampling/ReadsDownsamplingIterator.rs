//! Pull reads through a push-based read downsampler, preserving look-ahead.
#![allow(non_snake_case)]
use crate::{
    push_pull_transformer::PushPullTransformer,
    push_to_pull_iterator::{PushInput, PushToPullIterator},
    read_filtering_iterator::ReadIterator,
    reads_downsampler::ReadsDownsampler,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::collections::VecDeque;
struct Input<I>(I);
struct Sampler<D>(D);
impl<D: ReadsDownsampler<GlobalRef>> PushPullTransformer for Sampler<D> {
    fn submit(&mut self, env: &mut JNIEnv, item: &JObject) -> HtsResult<()> {
        let read = env.new_global_ref(item)?;
        self.0.submit(env, read)
    }
    fn hasFinalizedItems(&self) -> bool {
        self.0.hasFinalizedItems()
    }
    fn consumeFinalizedItems(&mut self) -> VecDeque<GlobalRef> {
        self.0.consumeFinalizedItems().into()
    }
    fn signalEndOfInput(&mut self, _env: &mut JNIEnv) -> HtsResult<()> {
        self.0.signalEndOfInput();
        Ok(())
    }
}
impl<I: ReadIterator, D: ReadsDownsampler<GlobalRef>> PushInput<Sampler<D>> for Input<I> {
    fn hasNext(&mut self, env: &mut JNIEnv) -> HtsResult<bool> {
        self.0.hasNext(env)
    }
    fn submitNext(&mut self, env: &mut JNIEnv, transformer: &mut Sampler<D>) -> HtsResult<()> {
        let read = self.0.next(env)?;
        transformer.0.submit(env, read)
    }
}
pub struct ReadsDownsamplingIterator<I, D>(PushToPullIterator<Sampler<D>, Input<I>>);
impl<I: ReadIterator, D: ReadsDownsampler<GlobalRef>> ReadsDownsamplingIterator<I, D> {
    pub fn new(env: &mut JNIEnv, iter: I, downsampler: D) -> HtsResult<Self> {
        if iter.isNull() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: iterator must not be null".into(),
            ));
        }
        Ok(Self(PushToPullIterator::fromInput(
            env,
            Input(iter),
            Sampler(downsampler),
        )?))
    }
    pub fn remove(&self) -> HtsResult<()> {
        self.0.remove()
    }
    pub fn iterator(&mut self) -> &mut Self {
        self
    }
}
impl<I: ReadIterator, D: ReadsDownsampler<GlobalRef>> ReadIterator
    for ReadsDownsamplingIterator<I, D>
{
    fn hasNext(&mut self, _env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(self.0.hasNext())
    }
    fn next(&mut self, env: &mut JNIEnv) -> HtsResult<GlobalRef> {
        self.0.next(env)
    }
}

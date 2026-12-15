//! GATK 4.7.0.0 PushToPullIterator over an HTSJDK input iterator.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    push_pull_transformer::PushPullTransformer,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::collections::VecDeque;
/// Native read pipelines can transfer a retained object directly. For a JVM
/// iterator, submit its local reference without allocating an extra global.
pub trait PushInput<T> {
    fn hasNext(&mut self, env: &mut JNIEnv) -> HtsResult<bool>;
    fn submitNext(&mut self, env: &mut JNIEnv, transformer: &mut T) -> HtsResult<()>;
}
impl<T: PushPullTransformer> PushInput<T> for GlobalRef {
    fn hasNext(&mut self, env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(invoke!(env, self.as_obj(), "hasNext", "()Z", &[])?.z()?)
    }
    fn submitNext(&mut self, env: &mut JNIEnv, transformer: &mut T) -> HtsResult<()> {
        let value = invoke!(env, self.as_obj(), "next", "()Ljava/lang/Object;", &[])?.l()?;
        let value = env.auto_local(value);
        transformer.submit(env, &value)
    }
}
pub struct PushToPullIterator<T, I = GlobalRef> {
    inputElements: I,
    transformer: T,
    cachedElements: VecDeque<GlobalRef>,
    nextElement: Option<GlobalRef>,
}
impl<T: PushPullTransformer> PushToPullIterator<T> {
    pub fn new(env: &mut JNIEnv, input: &JObject, transformer: T) -> HtsResult<Self> {
        if input.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: iterator must not be null".into(),
            ));
        }
        let input = env.new_global_ref(input)?;
        Self::fromInput(env, input, transformer)
    }
}
impl<T: PushPullTransformer, I: PushInput<T>> PushToPullIterator<T, I> {
    pub fn fromInput(env: &mut JNIEnv, inputElements: I, transformer: T) -> HtsResult<Self> {
        let mut result = Self {
            inputElements,
            transformer,
            cachedElements: VecDeque::new(),
            nextElement: None,
        };
        result.advanceToNextElement(env)?;
        Ok(result)
    }
    pub fn hasNext(&self) -> bool {
        self.nextElement.is_some()
    }
    pub fn next(&mut self, env: &mut JNIEnv) -> HtsResult<GlobalRef> {
        let item = self.nextElement.clone().ok_or_else(|| {
            Failure(
                3,
                "java.util.NoSuchElementException: next() called when there are no more items"
                    .into(),
            )
        })?;
        self.advanceToNextElement(env)?;
        Ok(item)
    }
    fn advanceToNextElement(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.nextElement = if self.readyToReleaseItems() || self.fillCache(env)? {
            self.cachedElements.pop_front()
        } else {
            None
        };
        Ok(())
    }
    fn readyToReleaseItems(&self) -> bool {
        !self.cachedElements.is_empty()
    }
    fn fillCache(&mut self, env: &mut JNIEnv) -> HtsResult<bool> {
        while self.inputElements.hasNext(env)? && !self.transformer.hasFinalizedItems() {
            self.inputElements.submitNext(env, &mut self.transformer)?;
        }
        if !self.inputElements.hasNext(env)? {
            self.transformer.signalEndOfInput(env)?;
        }
        self.cachedElements = self.transformer.consumeFinalizedItems();
        Ok(self.readyToReleaseItems())
    }
    pub fn remove(&self) -> HtsResult<()> {
        Err(Failure(
            3,
            "java.lang.UnsupportedOperationException: Cannot remove records via a Push".into(),
        ))
    }
    pub fn iterator(&mut self) -> &mut Self {
        self
    }
}

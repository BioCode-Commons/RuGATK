//! A read transformer runs only when a caller requests the next item.
#![allow(non_snake_case)]
use crate::{
    read_filtering_iterator::{exhausted, nonNull, ReadIterator},
    reference_types::HtsResult,
};
use jni::{objects::GlobalRef, JNIEnv};
pub struct ReadTransformingIterator<I, F> {
    nestedIterator: I,
    readTransformer: F,
}
impl<I: ReadIterator, F: FnMut(&mut JNIEnv, GlobalRef) -> HtsResult<GlobalRef>>
    ReadTransformingIterator<I, F>
{
    pub fn new(nestedIterator: I, readTransformer: F) -> HtsResult<Self> {
        nonNull(&nestedIterator)?;
        Ok(Self {
            nestedIterator,
            readTransformer,
        })
    }
    pub fn iterator(&mut self) -> &mut Self {
        self
    }
}
impl<I: ReadIterator, F: FnMut(&mut JNIEnv, GlobalRef) -> HtsResult<GlobalRef>> ReadIterator
    for ReadTransformingIterator<I, F>
{
    fn hasNext(&mut self, env: &mut JNIEnv) -> HtsResult<bool> {
        self.nestedIterator.hasNext(env)
    }
    fn next(&mut self, env: &mut JNIEnv) -> HtsResult<GlobalRef> {
        if !self.hasNext(env)? {
            return Err(exhausted());
        }
        let read = self.nestedIterator.next(env)?;
        (self.readTransformer)(env, read)
    }
}

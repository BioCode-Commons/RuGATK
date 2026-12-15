//! Prefetch the first passing read at construction and its successor before returning it.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

pub trait ReadIterator {
    fn hasNext(&mut self, env: &mut JNIEnv) -> HtsResult<bool>;
    fn next(&mut self, env: &mut JNIEnv) -> HtsResult<GlobalRef>;
    fn isNull(&self) -> bool {
        false
    }
}
impl ReadIterator for GlobalRef {
    fn isNull(&self) -> bool {
        self.as_obj().is_null()
    }
    fn hasNext(&mut self, env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(invoke!(env, self.as_obj(), "hasNext", "()Z", &[])?.z()?)
    }
    fn next(&mut self, env: &mut JNIEnv) -> HtsResult<GlobalRef> {
        let item = invoke!(env, self.as_obj(), "next", "()Ljava/lang/Object;", &[])?.l()?;
        let item = env.auto_local(item);
        Ok(env.new_global_ref(&item)?)
    }
}
pub(crate) fn nonNull(input: &impl ReadIterator) -> HtsResult<()> {
    if input.isNull() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        ));
    }
    Ok(())
}
pub(crate) fn exhausted() -> Failure {
    Failure(
        3,
        "java.util.NoSuchElementException: Iterator exhausted".into(),
    )
}
pub struct ReadFilteringIterator<I, F> {
    nestedIterator: I,
    readFilter: F,
    nextRead: Option<GlobalRef>,
}
impl<I: ReadIterator, F: FnMut(&mut JNIEnv, &JObject) -> HtsResult<bool>>
    ReadFilteringIterator<I, F>
{
    pub fn new(env: &mut JNIEnv, nestedIterator: I, readFilter: F) -> HtsResult<Self> {
        nonNull(&nestedIterator)?;
        let mut result = Self {
            nestedIterator,
            readFilter,
            nextRead: None,
        };
        result.nextRead = result.loadNextRead(env)?;
        Ok(result)
    }
    fn loadNextRead(&mut self, env: &mut JNIEnv) -> HtsResult<Option<GlobalRef>> {
        while self.nestedIterator.hasNext(env)? {
            let read = self.nestedIterator.next(env)?;
            if (self.readFilter)(env, read.as_obj())? {
                return Ok((!read.as_obj().is_null()).then_some(read));
            }
        }
        Ok(None)
    }
    pub fn iterator(&mut self) -> &mut Self {
        self
    }
}
impl<I: ReadIterator, F: FnMut(&mut JNIEnv, &JObject) -> HtsResult<bool>> ReadIterator
    for ReadFilteringIterator<I, F>
{
    fn hasNext(&mut self, _env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(self.nextRead.is_some())
    }
    fn next(&mut self, env: &mut JNIEnv) -> HtsResult<GlobalRef> {
        if self.nextRead.is_none() {
            return Err(exhausted());
        }
        let next = self.loadNextRead(env)?;
        Ok(std::mem::replace(&mut self.nextRead, next).expect("prefetched read"))
    }
}

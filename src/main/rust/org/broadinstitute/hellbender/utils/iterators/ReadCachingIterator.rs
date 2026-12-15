//! Reads seen by the assembly-region traversal since its previous cache drain.
#![allow(non_snake_case)]
use crate::{
    read_filtering_iterator::ReadIterator,
    reference_types::{Failure, HtsResult},
};
use jni::{objects::GlobalRef, JNIEnv};

const INITIAL_CACHE_CAPACITY: usize = 10000;

pub struct ReadCachingIterator<I> {
    wrappedIter: I,
    cache: Vec<GlobalRef>,
}
impl<I: ReadIterator> ReadCachingIterator<I> {
    pub fn new(wrappedIter: I) -> Self {
        Self {
            wrappedIter,
            cache: Vec::with_capacity(INITIAL_CACHE_CAPACITY),
        }
    }
    pub fn consumeCachedReads(&mut self) -> Vec<GlobalRef> {
        std::mem::replace(&mut self.cache, Vec::with_capacity(INITIAL_CACHE_CAPACITY))
    }
    pub fn remove(&self) -> HtsResult<()> {
        Err(Failure(
            3,
            "java.lang.UnsupportedOperationException: remove() not supported".into(),
        ))
    }
}
impl<I: ReadIterator> ReadIterator for ReadCachingIterator<I> {
    fn hasNext(&mut self, env: &mut JNIEnv) -> HtsResult<bool> {
        self.wrappedIter.hasNext(env)
    }
    fn next(&mut self, env: &mut JNIEnv) -> HtsResult<GlobalRef> {
        if !self.hasNext(env)? {
            return Err(Failure(
                3,
                "java.util.NoSuchElementException: next() called when there are no more items"
                    .into(),
            ));
        }
        let read = self.wrappedIter.next(env)?;
        self.cache.push(read.clone());
        Ok(read)
    }
}

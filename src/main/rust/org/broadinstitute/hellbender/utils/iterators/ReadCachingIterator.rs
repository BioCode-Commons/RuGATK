//! Retain the same handles delivered to the caller until the next cache drain.
#![allow(non_snake_case)]

use crate::{
    close_at_end_iterator::Cursor,
    failure::{Failure, HtsResult},
};
use std::sync::Arc;

const INITIAL_CACHE_CAPACITY: usize = 10_000;

pub struct ReadCachingIterator<I, T: ?Sized> {
    wrappedIter: I,
    cache: Vec<Arc<T>>,
}

impl<I: Cursor<Item = Arc<T>>, T: ?Sized> ReadCachingIterator<I, T> {
    pub fn new(wrappedIter: I) -> Self {
        Self {
            wrappedIter,
            cache: Vec::with_capacity(INITIAL_CACHE_CAPACITY),
        }
    }

    pub fn consumeCachedReads(&mut self) -> Vec<Arc<T>> {
        std::mem::replace(&mut self.cache, Vec::with_capacity(INITIAL_CACHE_CAPACITY))
    }
}

impl<I: Cursor<Item = Arc<T>>, T: ?Sized> Cursor for ReadCachingIterator<I, T> {
    type Item = Arc<T>;

    fn hasNext(&mut self) -> HtsResult<bool> {
        self.wrappedIter.hasNext()
    }

    fn next(&mut self) -> HtsResult<Self::Item> {
        if !self.hasNext()? {
            return Err(Failure(
                3,
                "java.util.NoSuchElementException: next() called when there are no more items".into(),
            ));
        }
        let nextRead = self.wrappedIter.next()?;
        self.cache.push(Arc::clone(&nextRead));
        Ok(nextRead)
    }

    fn remove(&mut self) -> HtsResult<()> {
        Err(Failure(
            3,
            "java.lang.UnsupportedOperationException: remove() not supported".into(),
        ))
    }
}

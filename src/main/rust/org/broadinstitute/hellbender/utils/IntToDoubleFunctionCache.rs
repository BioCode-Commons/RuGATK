//! Integer-indexed function values. Readers keep seeing the previous complete
//! table while one writer computes the missing suffix.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use std::{
    sync::{Condvar, Mutex, RwLock, RwLockReadGuard},
    thread::{self, ThreadId},
};

type DebugLogger = Box<dyn Fn(&str) + Send + Sync>;

// Java synchronized allows compute() to call back into its own cache. Only
// the outermost call on a thread releases the monitor, including on errors.
#[derive(Default)]
struct ExpansionLock {
    owner: Mutex<Option<ThreadId>>,
    available: Condvar,
}

struct ExpansionGuard<'a>(&'a ExpansionLock);

impl ExpansionLock {
    fn enter(&self) -> Option<ExpansionGuard<'_>> {
        let current = thread::current().id();
        let mut owner = self.owner.lock().unwrap_or_else(|e| e.into_inner());
        while let Some(id) = *owner {
            if id == current {
                return None;
            }
            owner = self.available.wait(owner).unwrap_or_else(|e| e.into_inner());
        }
        *owner = Some(current);
        Some(ExpansionGuard(self))
    }
}

impl Drop for ExpansionGuard<'_> {
    fn drop(&mut self) {
        *self.0.owner.lock().unwrap_or_else(|e| e.into_inner()) = None;
        self.0.available.notify_one();
    }
}

pub struct IntToDoubleFunctionCache<F> {
    cache: RwLock<Vec<f64>>,
    expansion: ExpansionLock,
    maxSize: i32,
    compute: F,
    debug: Option<DebugLogger>,
}

impl<F: Fn(i32) -> HtsResult<f64>> IntToDoubleFunctionCache<F> {
    /// Bind the subclass's maximum and function once for the life of this cache.
    pub fn new(maxSize: i32, compute: F) -> Self {
        Self {
            cache: RwLock::new(Vec::new()),
            expansion: ExpansionLock::default(),
            maxSize,
            compute,
            debug: None,
        }
    }

    pub fn setDebugLogger(&mut self, logger: impl Fn(&str) + Send + Sync + 'static) {
        self.debug = Some(Box::new(logger));
    }

    pub fn maxSize(&self) -> i32 {
        self.maxSize
    }

    fn read(&self) -> RwLockReadGuard<'_, Vec<f64>> {
        self.cache.read().unwrap_or_else(|e| e.into_inner())
    }

    pub fn size(&self) -> i32 {
        self.read().len() as i32
    }

    pub fn get(&self, i: i32) -> HtsResult<f64> {
        if i < 0 {
            return Err(Failure(
                3,
                format!(
                    "java.lang.IllegalArgumentException: Cache doesn't apply to negative number {i}"
                ),
            ));
        }
        let length = {
            let cache = self.read();
            if let Some(&value) = cache.get(i as usize) {
                return Ok(value);
            }
            cache.len() as i32
        };
        // A previous expansion may have filled entries beyond maxSize.
        // The limit applies only to misses, never to an existing entry.
        if i >= self.maxSize() {
            return (self.compute)(i);
        }
        let newCapacity = i.wrapping_add(10).max(length.wrapping_mul(2));
        if let Some(debug) = &self.debug {
            debug(&format!(
                "cache miss {i} > {} expanding to {newCapacity}",
                length - 1
            ));
        }
        self.expandCache(newCapacity)?;
        let cache = self.read();
        // Both capacity candidates use signed Java int arithmetic. In the
        // overflow case the selected capacity may still be smaller than i.
        cache.get(i as usize).copied().ok_or_else(|| {
            Failure(
                3,
                format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",
                    cache.len()
                ),
            )
        })
    }

    /// The requested index is inclusive, even on explicit expansion above maxSize.
    pub fn expandCache(&self, newCapacity: i32) -> HtsResult<()> {
        let _writer = self.expansion.enter();
        let cache = self.read();
        let start = cache.len() as i32;
        if newCapacity < start {
            return Ok(());
        }
        let length = newCapacity.wrapping_add(1);
        if length < 0 {
            return Err(Failure(
                3,
                format!("java.lang.NegativeArraySizeException: {length}"),
            ));
        }
        if length >= i32::MAX - 1 {
            return Err(Failure(
                3,
                "java.lang.OutOfMemoryError: Requested array size exceeds VM limit".into(),
            ));
        }
        let mut newCache = Vec::new();
        newCache
            .try_reserve_exact(length as usize)
            .map_err(|_| Failure(3, "java.lang.OutOfMemoryError: Java heap space".into()))?;
        newCache.extend_from_slice(&cache);
        drop(cache);
        for i in start..length {
            newCache.push((self.compute)(i)?);
        }
        // A failed computation must leave every published value and size intact.
        *self.cache.write().unwrap_or_else(|e| e.into_inner()) = newCache;
        Ok(())
    }
}

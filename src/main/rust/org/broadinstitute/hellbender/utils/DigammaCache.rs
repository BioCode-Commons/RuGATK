//! Cache the integer arguments of Commons Math Gamma.digamma.
#![allow(non_snake_case)]

use crate::{failure::HtsResult, int_to_double_function_cache::IntToDoubleFunctionCache};

pub struct DigammaCache {
    values: IntToDoubleFunctionCache<fn(i32) -> HtsResult<f64>>,
}

impl Default for DigammaCache {
    fn default() -> Self {
        Self::new()
    }
}

impl DigammaCache {
    const CACHE_SIZE: i32 = 100_000;

    pub fn new() -> Self {
        let compute: fn(i32) -> HtsResult<f64> = Self::compute;
        Self {
            values: IntToDoubleFunctionCache::new(Self::CACHE_SIZE, compute),
        }
    }

    pub fn maxSize(&self) -> i32 {
        Self::CACHE_SIZE
    }

    fn compute(n: i32) -> HtsResult<f64> {
        // Every Java int is exactly representable as a double, including
        // zero, whose digamma value is negative infinity.
        Ok(commons_math::special::digamma(f64::from(n)))
    }

    pub fn get(&self, i: i32) -> HtsResult<f64> {
        self.values.get(i)
    }

    pub fn expandCache(&self, newCapacity: i32) -> HtsResult<()> {
        self.values.expandCache(newCapacity)
    }

    pub fn size(&self) -> i32 {
        self.values.size()
    }

    pub fn setDebugLogger(&mut self, logger: impl Fn(&str) + Send + Sync + 'static) {
        self.values.setDebugLogger(logger);
    }
}

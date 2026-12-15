//! Integer-indexed cache shared by GATK's integer-to-double functions.
#![allow(non_snake_case)]
use crate::{kmer::invalid, reference_types::HtsResult};
#[derive(Default)]
pub struct IntToDoubleFunctionCache {
    cache: Vec<f64>,
}
impl IntToDoubleFunctionCache {
    pub fn size(&self) -> usize {
        self.cache.len()
    }
    pub fn get(
        &mut self,
        i: i32,
        maxSize: usize,
        mut compute: impl FnMut(i32) -> HtsResult<f64>,
    ) -> HtsResult<f64> {
        if i < 0 {
            return Err(invalid(format!(
                "Cache doesn't apply to negative number {i}"
            )));
        }
        let n = i as usize;
        if n >= self.size() {
            if n >= maxSize {
                return compute(i);
            }
            self.expandCache((n + 10).max(2 * self.size()), compute)?;
        }
        Ok(self.cache[n])
    }
    pub fn expandCache(
        &mut self,
        newCapacity: usize,
        mut compute: impl FnMut(i32) -> HtsResult<f64>,
    ) -> HtsResult<()> {
        if newCapacity < self.size() {
            return Ok(());
        }
        let start = self.size();
        self.cache.reserve(newCapacity + 1 - start);
        for i in start..=newCapacity {
            match compute(i as i32) {
                Ok(value) => self.cache.push(value),
                Err(err) => {
                    self.cache.truncate(start);
                    return Err(err);
                }
            }
        }
        Ok(())
    }
}

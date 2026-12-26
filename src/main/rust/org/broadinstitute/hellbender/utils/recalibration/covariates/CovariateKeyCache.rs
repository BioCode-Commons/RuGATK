//! Cache of mutable BQSR key arrays, indexed only by read length.
#![allow(non_snake_case)]

use crate::lru_cache::LRUCache;

const LRU_CACHE_SIZE: usize = 500;

#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub struct NullObject;

/// Values are array handles. Cloning a handle must preserve the identity of its array.
pub struct CovariateKeyCache<M> {
    keysCache: LRUCache<i32, M>,
}

impl<M> Default for CovariateKeyCache<M> {
    fn default() -> Self {
        Self {
            keysCache: LRUCache::new(LRU_CACHE_SIZE),
        }
    }
}

impl<M> CovariateKeyCache<M> {
    pub fn get(&mut self, readLength: i32) -> Option<&M> {
        self.keysCache.get(&readLength)
    }

    pub fn put(&mut self, readLength: i32, keys: Option<M>) -> Result<(), NullObject> {
        let keys = keys.ok_or(NullObject)?;
        self.keysCache.put(readLength, keys);
        Ok(())
    }

    pub fn size(&self) -> usize {
        self.keysCache.size()
    }
}

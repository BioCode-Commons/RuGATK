//! Cache of mutable BQSR key arrays, indexed only by read length.
#![allow(non_snake_case)]

use std::collections::{HashMap, VecDeque};

const LRU_CACHE_SIZE: usize = 500;

#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub struct NullObject;

/// Values are array handles. Cloning a handle must preserve the identity of its array.
pub struct CovariateKeyCache<M> {
    keysCache: HashMap<i32, M>,
    accessOrder: VecDeque<i32>,
}

impl<M> Default for CovariateKeyCache<M> {
    fn default() -> Self {
        Self {
            keysCache: HashMap::new(),
            accessOrder: VecDeque::new(),
        }
    }
}

impl<M> CovariateKeyCache<M> {
    fn accessed(&mut self, readLength: i32) {
        if self.accessOrder.back() == Some(&readLength) {
            return;
        }
        if let Some(position) = self.accessOrder.iter().position(|&key| key == readLength) {
            self.accessOrder.remove(position);
        }
        self.accessOrder.push_back(readLength);
    }

    pub fn get(&mut self, readLength: i32) -> Option<&M> {
        if self.keysCache.contains_key(&readLength) {
            self.accessed(readLength);
        }
        self.keysCache.get(&readLength)
    }

    pub fn put(&mut self, readLength: i32, keys: Option<M>) -> Result<(), NullObject> {
        let keys = keys.ok_or(NullObject)?;
        self.keysCache.insert(readLength, keys);
        self.accessed(readLength);
        if self.keysCache.len() > LRU_CACHE_SIZE {
            if let Some(eldest) = self.accessOrder.pop_front() {
                self.keysCache.remove(&eldest);
            }
        }
        Ok(())
    }

    pub fn size(&self) -> usize {
        self.keysCache.len()
    }
}

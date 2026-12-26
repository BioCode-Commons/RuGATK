//! Bounded access-order map used by CovariateKeyCache. Links are stable
//! indices into the entry vector, so a hit never shifts or clones a value.
#![allow(non_snake_case)]

use std::{collections::HashMap, hash::Hash};

struct Entry<K, V> {
    key: K,
    value: V,
    older: Option<usize>,
    newer: Option<usize>,
}

pub struct LRUCache<K, V> {
    maxCapacity: usize,
    index: HashMap<K, usize>,
    entries: Vec<Entry<K, V>>,
    eldest: Option<usize>,
    newest: Option<usize>,
}

impl<K: Eq + Hash + Clone, V> LRUCache<K, V> {
    pub fn new(maxCapacity: usize) -> Self {
        Self {
            maxCapacity,
            index: HashMap::new(),
            entries: Vec::new(),
            eldest: None,
            newest: None,
        }
    }

    pub fn size(&self) -> usize {
        self.entries.len()
    }

    fn unlink(&mut self, id: usize) {
        let Entry { older, newer, .. } = self.entries[id];
        if let Some(i) = older {
            self.entries[i].newer = newer;
        } else {
            self.eldest = newer;
        }
        if let Some(i) = newer {
            self.entries[i].older = older;
        } else {
            self.newest = older;
        }
    }

    fn linkLast(&mut self, id: usize) {
        self.entries[id].older = self.newest;
        self.entries[id].newer = None;
        if let Some(last) = self.newest {
            self.entries[last].newer = Some(id);
        } else {
            self.eldest = Some(id);
        }
        self.newest = Some(id);
    }

    fn access(&mut self, key: &K) -> Option<usize> {
        // Adjacent reads often have the same length. The tail is already
        // in the required position and needs no map lookup or relinking.
        if let Some(last) = self.newest {
            if self.entries[last].key == *key {
                return Some(last);
            }
        }
        let id = *self.index.get(key)?;
        self.unlink(id);
        self.linkLast(id);
        Some(id)
    }

    pub fn get(&mut self, key: &K) -> Option<&V> {
        let id = self.access(key)?;
        Some(&self.entries[id].value)
    }

    fn removeEldestEntry(&self, sizeAfterInsert: usize) -> bool {
        sizeAfterInsert > self.maxCapacity
    }

    pub fn put(&mut self, key: K, value: V) -> Option<V> {
        if let Some(id) = self.access(&key) {
            return Some(std::mem::replace(&mut self.entries[id].value, value));
        }
        let entry = Entry {
            key: key.clone(),
            value,
            older: None,
            newer: None,
        };
        // The Java map checks its size after insertion. On a miss that
        // would overflow, reuse the slot of the eldest entry immediately.
        let id = if self.removeEldestEntry(self.size() + 1) {
            let first = self.eldest?; // A zero-capacity map stays empty.
            self.unlink(first);
            self.index.remove(&self.entries[first].key);
            self.entries[first] = entry;
            first
        } else {
            self.entries.push(entry);
            self.entries.len() - 1
        };
        self.index.insert(key, id);
        self.linkLast(id);
        None
    }
}

//! Bounded access-order map used by CovariateKeyCache. Links are indices
//! into the entry vector, so a hit never shifts or clones a value.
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

    /// LinkedHashMap receives maxCapacity + 1 using signed Java arithmetic.
    /// A limit of -1 constructs successfully and evicts every insertion.
    pub fn newChecked(maxCapacity: i32) -> crate::failure::HtsResult<Self> {
        let initialCapacity = maxCapacity.wrapping_add(1);
        if initialCapacity < 0 {
            let error = rupicard_jdk::java::util::hash_map::IllegalArgumentException {
                initialCapacity,
            };
            return Err(crate::failure::Failure(
                3,
                format!("{}: {}", error.class_name(), error.message()),
            ));
        }
        Ok(Self::new(maxCapacity.max(0) as usize))
    }

    pub fn size(&self) -> usize {
        self.entries.len()
    }

    pub fn isEmpty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Neither membership checks nor iteration count as accesses.
    pub fn containsKey(&self, key: &K) -> bool {
        self.index.contains_key(key)
    }

    /// Borrow the entries in least-to-most-recent access order.
    pub fn entrySet(&self) -> impl Iterator<Item = (&K, &V)> {
        let mut current = self.eldest;
        std::iter::from_fn(move || {
            let entry = &self.entries[current?];
            current = entry.newer;
            Some((&entry.key, &entry.value))
        })
    }

    pub fn clear(&mut self) {
        self.index.clear();
        self.entries.clear();
        self.eldest = None;
        self.newest = None;
    }

    pub fn remove(&mut self, key: &K) -> Option<V> {
        let id = self.index.remove(key)?;
        self.unlink(id);
        let removed = self.entries.swap_remove(id);
        if let Some(moved) = self.entries.get(id) {
            // Repair references to the old last slot without touching access order.
            *self.index.get_mut(&moved.key).expect("indexed cache entry") = id;
            let (older, newer) = (moved.older, moved.newer);
            if let Some(previous) = older {
                self.entries[previous].newer = Some(id);
            } else {
                self.eldest = Some(id);
            }
            if let Some(next) = newer {
                self.entries[next].older = Some(id);
            } else {
                self.newest = Some(id);
            }
        }
        Some(removed.value)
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

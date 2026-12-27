//! Unique entries with GATK's chain-head iteration order and Java key hashes.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hopscotch_collection::{HopscotchCollection, HopscotchEntry},
};

pub struct HopscotchSet<T: HopscotchEntry>(HopscotchCollection<T>);

impl<T: HopscotchEntry> HopscotchSet<T> {
    pub fn new(capacity: i32) -> Self {
        Self(HopscotchCollection::withCollisionTest(capacity, |a, b| {
            a.toKey() == b.toKey()
        }))
    }

    pub fn size(&self) -> usize {
        self.0.size()
    }
    pub fn capacity(&self) -> usize {
        self.0.capacity()
    }
    pub fn isEmpty(&self) -> bool {
        self.0.isEmpty()
    }
    pub fn clear(&mut self) {
        self.0.clear()
    }
    pub fn add(&mut self, entry: T) -> HtsResult<bool> {
        self.0.add(entry)
    }
    pub fn find(&self, key: &T::Key) -> Option<&T> {
        self.0.find(key)
    }
    pub fn contains(&self, key: &T::Key) -> bool {
        self.0.contains(key)
    }
    pub fn remove(&mut self, key: &T::Key) -> bool {
        self.0.remove(key)
    }
    pub fn take(&mut self, key: &T::Key) -> Option<T> {
        self.0.take(key)
    }
    pub fn iterator(&self) -> impl Iterator<Item = &T> {
        self.0.iterator()
    }

    pub fn hashCode(&self) -> i32 {
        self.iterator().fold(0i32, |hash, value| {
            hash.wrapping_add(T::keyHash(value.toKey()))
        })
    }

    pub fn equals(&self, other: &Self) -> bool {
        std::ptr::eq(self, other)
            || (self.size() == other.size()
                && other.iterator().all(|item| self.contains(item.toKey())))
    }
}

impl HopscotchEntry for String {
    type Key = str;
    fn toKey(&self) -> &str {
        self
    }
    fn keyHash(key: &str) -> i32 {
        // String.hashCode uses UTF-16 code units and wrapping signed ints.
        // Hash in place without allocating a temporary Java string.
        key.encode_utf16().fold(0i32, |h, u| {
            h.wrapping_mul(31).wrapping_add(i32::from(u))
        })
    }
}

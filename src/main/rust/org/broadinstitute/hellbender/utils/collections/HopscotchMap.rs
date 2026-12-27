//! A set of map entries, unique by key. Insertion keeps the first value.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hopscotch_collection::{HopscotchCollection, HopscotchEntry},
    hopscotch_multi_map::collectEntries,
};
use std::ops::{Deref, DerefMut};

/// HopscotchSet.hashCode hashes whole entries. Its equals method calls
/// containsAll on the other set, passing each entry itself as a lookup key.
pub trait HopscotchMapEntry: HopscotchEntry {
    fn entryHash(&self) -> i32;
    fn entryAsKey(&self) -> Option<&Self::Key>;
}

impl HopscotchMapEntry for crate::qname_and_interval::QNameAndInterval {
    fn entryHash(&self) -> i32 {
        self.hashCode()
    }
    fn entryAsKey(&self) -> Option<&str> {
        // String.equals(QNameAndInterval) is always false.
        None
    }
}

pub struct HopscotchMap<T: HopscotchEntry>(HopscotchCollection<T>);

impl<T: HopscotchEntry> HopscotchMap<T> {
    pub fn new(capacity: i32) -> Self {
        Self(HopscotchCollection::withCollisionTest(capacity, Self::entryCollides))
    }

    pub fn fromCollection(entries: impl ExactSizeIterator<Item = T>) -> HtsResult<Self> {
        Ok(Self(collectEntries(entries, Self::entryCollides)?))
    }

    fn entryCollides(left: &T, right: &T) -> bool {
        left.toKey() == right.toKey()
    }
}

impl<T: HopscotchMapEntry> HopscotchMap<T> {
    pub fn hashCode(&self) -> i32 {
        self.iterator().fold(0i32, |hash, entry| hash.wrapping_add(entry.entryHash()))
    }

    pub fn equals(&self, other: &Self) -> bool {
        std::ptr::eq(self, other)
            || (self.size() == other.size()
                && other.iterator().all(|entry| {
                    entry.entryAsKey().is_some_and(|key| self.contains(key))
                }))
    }
}

impl<T: HopscotchEntry> Default for HopscotchMap<T> {
    fn default() -> Self {
        Self::new(12000)
    }
}

impl<T: HopscotchEntry> Deref for HopscotchMap<T> {
    type Target = HopscotchCollection<T>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl<T: HopscotchEntry> DerefMut for HopscotchMap<T> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

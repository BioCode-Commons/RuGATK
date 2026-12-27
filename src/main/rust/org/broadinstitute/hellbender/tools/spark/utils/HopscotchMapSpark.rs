//! Spark map with first-entry-wins semantics for duplicate keys.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hopscotch_collection::HopscotchEntry,
    hopscotch_collection_spark::{collectEntries, deserialize, SparkElement},
    hopscotch_multi_map_spark::HopscotchMultiMapSpark,
};
use std::{io::Read, ops::{Deref, DerefMut}};

pub struct HopscotchMapSpark<T: HopscotchEntry>(HopscotchMultiMapSpark<T>);
impl<T: HopscotchEntry> HopscotchMapSpark<T> {
    pub fn new(capacity: i32) -> Self {
        Self(HopscotchMultiMapSpark::withCollisionTest(capacity, Self::entryCollides))
    }
    pub fn fromCollection(entries: impl ExactSizeIterator<Item = T>) -> HtsResult<Self> {
        collectEntries(entries, Self::new, |table, entry| table.add(entry))
    }
    fn entryCollides(left: &T, right: &T) -> bool {
        left.toKey() == right.toKey()
    }
}
impl<T: HopscotchEntry + SparkElement> HopscotchMapSpark<T> {
    pub fn deserialize(input: &mut impl Read, references: bool, maxCapacity: usize) -> HtsResult<Self> {
        deserialize(input, references, maxCapacity, Self::new, |table, item| table.add(item))
    }
}
impl<T: HopscotchEntry> Default for HopscotchMapSpark<T> {
    fn default() -> Self { Self::new(12000) }
}
impl<T: HopscotchEntry> Deref for HopscotchMapSpark<T> {
    type Target = HopscotchMultiMapSpark<T>;
    fn deref(&self) -> &Self::Target { &self.0 }
}
impl<T: HopscotchEntry> DerefMut for HopscotchMapSpark<T> {
    fn deref_mut(&mut self) -> &mut Self::Target { &mut self.0 }
}

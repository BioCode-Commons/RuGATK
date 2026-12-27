//! Spark map permitting more than one entry per key, including exact repeats.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hopscotch_collection::{HopscotchCollection, HopscotchEntry},
    hopscotch_collection_spark::{collectEntries, deserialize, serialize, SparkElement},
};
use std::{io::{Read, Write}, ops::{Deref, DerefMut}};

pub struct HopscotchMultiMapSpark<T: HopscotchEntry>(HopscotchCollection<T>);
impl<T: HopscotchEntry> HopscotchMultiMapSpark<T> {
    pub fn new(capacity: i32) -> Self { Self(HopscotchCollection::new(capacity)) }
    pub fn fromCollection(entries: impl ExactSizeIterator<Item = T>) -> HtsResult<Self> {
        collectEntries(entries, Self::new, |table, entry| table.add(entry))
    }
    pub(crate) fn withCollisionTest(capacity: i32, test: fn(&T, &T) -> bool) -> Self {
        Self(HopscotchCollection::withCollisionTest(capacity, test))
    }
}
impl<T: HopscotchEntry + SparkElement> HopscotchMultiMapSpark<T> {
    pub fn serialize(&self, out: &mut impl Write, references: bool) -> HtsResult<()> {
        serialize(out, references, self.capacity(), self.size(),
                  self.chainHeads().chain(self.squatters()))
    }
    pub fn deserialize(input: &mut impl Read, references: bool, maxCapacity: usize) -> HtsResult<Self> {
        deserialize(input, references, maxCapacity, Self::new, |table, item| table.add(item))
    }
}
impl<T: HopscotchEntry> Default for HopscotchMultiMapSpark<T> {
    fn default() -> Self { Self::new(12000) }
}
impl<T: HopscotchEntry> Deref for HopscotchMultiMapSpark<T> {
    type Target = HopscotchCollection<T>;
    fn deref(&self) -> &Self::Target { &self.0 }
}
impl<T: HopscotchEntry> DerefMut for HopscotchMultiMapSpark<T> {
    fn deref_mut(&mut self) -> &mut Self::Target { &mut self.0 }
}

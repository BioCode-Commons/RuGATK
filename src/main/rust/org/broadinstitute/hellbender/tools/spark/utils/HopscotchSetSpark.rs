//! Ordered hopscotch set using the complete value for both hash and equality.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hopscotch_collection_spark::{collectEntries, deserialize, HopscotchCollectionSpark, SparkElement},
};
use std::{io::Read, ops::{Deref, DerefMut}};

pub struct HopscotchSetSpark<T: SparkElement>(HopscotchCollectionSpark<T>);
impl<T: SparkElement> HopscotchSetSpark<T> {
    pub fn new(capacity: i32) -> Self { Self(HopscotchCollectionSpark::unique(capacity)) }
    pub fn fromCollection(entries: impl ExactSizeIterator<Item = T>) -> HtsResult<Self> {
        collectEntries(entries, Self::new, |table, entry| table.add(entry))
    }
    pub fn equals(&self, other: &Self) -> bool {
        std::ptr::eq(self, other)
            || (self.size() == other.size() && other.iterator().all(|item| self.contains(item)))
    }
    pub fn hashCode(&self) -> i32 {
        self.iterator().map(SparkElement::hashCode).fold(0, i32::wrapping_add)
    }
    pub fn deserialize(input: &mut impl Read, references: bool, maxCapacity: usize) -> HtsResult<Self> {
        deserialize(input, references, maxCapacity, Self::new, |table, item| table.add(item))
    }
}
impl<T: SparkElement> Default for HopscotchSetSpark<T> {
    fn default() -> Self { Self::new(12000) }
}
impl<T: SparkElement> Deref for HopscotchSetSpark<T> {
    type Target = HopscotchCollectionSpark<T>;
    fn deref(&self) -> &Self::Target { &self.0 }
}
impl<T: SparkElement> DerefMut for HopscotchSetSpark<T> {
    fn deref_mut(&mut self) -> &mut Self::Target { &mut self.0 }
}

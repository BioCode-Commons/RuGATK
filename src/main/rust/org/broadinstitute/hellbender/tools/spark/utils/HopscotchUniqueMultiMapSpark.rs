//! The Spark multimap allows repeated keys but suppresses equal entries.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hopscotch_collection::{HopscotchCollection, HopscotchEntry},
    hopscotch_collection_spark::{collectEntries, deserialize, SparkElement},
    hopscotch_multi_map_spark::HopscotchMultiMapSpark,
};
use std::ops::{Deref, DerefMut};

pub struct HopscotchUniqueMultiMapSpark<T: HopscotchEntry + Eq>(HopscotchMultiMapSpark<T>);

impl<T: HopscotchEntry + Eq> HopscotchUniqueMultiMapSpark<T> {
    pub fn new(capacity: i32) -> Self {
        Self(HopscotchMultiMapSpark::withCollisionTest(capacity, Self::entryCollides))
    }
    pub fn fromCollection(entries: impl ExactSizeIterator<Item = T>) -> HtsResult<Self> {
        collectEntries(entries, Self::new, |table, entry| table.add(entry))
    }

    fn entryCollides(left: &T, right: &T) -> bool {
        left == right
    }
}

impl<T: HopscotchEntry + SparkElement> HopscotchUniqueMultiMapSpark<T> {
    pub fn serialize(&self, out: &mut impl std::io::Write, references: bool) -> HtsResult<()> {
        self.0.serialize(out, references)
    }
    pub fn deserialize(input: &mut impl std::io::Read, references: bool, maxCapacity: usize) -> HtsResult<Self> {
        deserialize(input, references, maxCapacity, Self::new, |table, item| table.add(item))
    }
}
impl<T: HopscotchEntry + Eq> Default for HopscotchUniqueMultiMapSpark<T> {
    fn default() -> Self { Self::new(12000) }
}

impl<T: HopscotchEntry + Eq> Deref for HopscotchUniqueMultiMapSpark<T> {
    type Target = HopscotchCollection<T>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl<T: HopscotchEntry + Eq> DerefMut for HopscotchUniqueMultiMapSpark<T> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

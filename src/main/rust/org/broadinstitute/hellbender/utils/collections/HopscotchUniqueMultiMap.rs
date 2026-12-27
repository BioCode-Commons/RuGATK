//! Each key may occur more than once, but equal entries cannot repeat.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hopscotch_collection::HopscotchEntry,
    hopscotch_multi_map::HopscotchMultiMap,
};
use std::ops::{Deref, DerefMut};

pub struct HopscotchUniqueMultiMap<T: HopscotchEntry + Eq>(HopscotchMultiMap<T>);

impl<T: HopscotchEntry + Eq> HopscotchUniqueMultiMap<T> {
    pub fn new(capacity: i32) -> Self {
        Self(HopscotchMultiMap::withCollisionTest(capacity, Self::entryCollides))
    }

    pub fn fromCollection(entries: impl ExactSizeIterator<Item = T>) -> HtsResult<Self> {
        Ok(Self(HopscotchMultiMap::fromEntries(entries, Self::entryCollides)?))
    }

    fn entryCollides(left: &T, right: &T) -> bool {
        left == right
    }
}

impl<T: HopscotchEntry + Eq> Default for HopscotchUniqueMultiMap<T> {
    fn default() -> Self {
        Self::new(12000)
    }
}

impl<T: HopscotchEntry + Eq> Deref for HopscotchUniqueMultiMap<T> {
    type Target = HopscotchMultiMap<T>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl<T: HopscotchEntry + Eq> DerefMut for HopscotchUniqueMultiMap<T> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

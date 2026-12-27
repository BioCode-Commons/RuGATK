//! Repeated keys and repeated entries are both permitted.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hopscotch_collection::{HopscotchCollection, HopscotchEntry},
};
use std::ops::{Deref, DerefMut};

pub struct HopscotchMultiMap<T: HopscotchEntry>(HopscotchCollection<T>);

impl<T: HopscotchEntry> HopscotchMultiMap<T> {
    pub fn new(capacity: i32) -> Self {
        Self(HopscotchCollection::new(capacity))
    }

    pub fn fromCollection(entries: impl ExactSizeIterator<Item = T>) -> HtsResult<Self> {
        Self::fromEntries(entries, |_, _| false)
    }

    pub(crate) fn withCollisionTest(capacity: i32, test: fn(&T, &T) -> bool) -> Self {
        Self(HopscotchCollection::withCollisionTest(capacity, test))
    }

    pub(crate) fn fromEntries(
        entries: impl ExactSizeIterator<Item = T>,
        test: fn(&T, &T) -> bool,
    ) -> HtsResult<Self> {
        Ok(Self(collectEntries(entries, test)?))
    }
}

// HopscotchCollection(Collection) sizes the table before adding the first
// entry. In Java each add already uses the subclass's collision predicate.
pub(crate) fn collectEntries<T: HopscotchEntry>(
    entries: impl ExactSizeIterator<Item = T>,
    entryCollides: fn(&T, &T) -> bool,
) -> HtsResult<HopscotchCollection<T>> {
    let size = i32::try_from(entries.len()).unwrap_or(i32::MAX);
    let mut table = HopscotchCollection::withCollisionTest(size, entryCollides);
    for entry in entries {
        table.add(entry)?;
    }
    Ok(table)
}

impl<T: HopscotchEntry> Default for HopscotchMultiMap<T> {
    fn default() -> Self {
        Self::new(12000)
    }
}

impl<T: HopscotchEntry> Deref for HopscotchMultiMap<T> {
    type Target = HopscotchCollection<T>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl<T: HopscotchEntry> DerefMut for HopscotchMultiMap<T> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

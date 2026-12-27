//! A fixed number of independently growing primitive long sets.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    long_hopscotch_set::{ioFailure, readInt, LongHopscotchSet},
    long_iterator::LongIterator,
    set_size_utils::{getLegalSizeBelow, legalSizes},
};
use std::{io::{Read, Write}, iter::Peekable};

#[derive(Debug, Eq, PartialEq)]
pub struct LargeLongHopscotchSet {
    sets: Vec<LongHopscotchSet>,
}

impl LargeLongHopscotchSet {
    pub fn new(numElements: i64) -> HtsResult<Self> {
        if numElements <= 0 {
            return Err(Failure(3,
                "java.lang.IllegalArgumentException: Number of elements must be greater than 0".into()));
        }
        // Reproduce the Java double-to-int narrowing after Math.sqrt,
        // including the strict upper bound in getLegalSizeBelow.
        let estimate = (numElements as f64).sqrt() as i32;
        let partitions = getLegalSizeBelow(i64::from(estimate), 1.0).unwrap_or(1);
        let elementsPerPartition = (numElements / partitions as i64 + 1) as i32;
        let mut sets = Vec::with_capacity(partitions);
        for _ in 0..partitions {
            sets.push(LongHopscotchSet::new(elementsPerPartition)?);
        }
        Ok(Self { sets })
    }

    /// The nested Kryo objects are written with reference tracking disabled.
    /// This writes the payload following any outer reference marker.
    pub fn serialize(&self, output: &mut impl Write) -> HtsResult<()> {
        output.write_all(&(self.sets.len() as i32).to_be_bytes()).map_err(ioFailure)?;
        for set in &self.sets {
            set.serialize(output)?;
        }
        Ok(())
    }

    pub fn deserialize(input: &mut impl Read, maxCapacity: usize) -> HtsResult<Self> {
        let numSets = readInt(input)? as usize;
        if numSets == 0 || numSets > maxCapacity / legalSizes[0] {
            return Err(Failure(69, "Invalid or oversized LargeLongHopscotchSet payload.".into()));
        }
        let mut remaining = maxCapacity;
        let mut sets = Vec::with_capacity(numSets);
        for _ in 0..numSets {
            let set = LongHopscotchSet::deserialize(input, remaining)?;
            remaining = remaining.checked_sub(set.capacity() as usize).ok_or_else(||
                Failure(69, "Oversized LargeLongHopscotchSet payload.".into()))?;
            sets.push(set);
        }
        Ok(Self { sets })
    }

    pub fn add(&mut self, entryValue: i64) -> HtsResult<bool> {
        let hash = LongHopscotchSet::longHash(entryValue);
        let index = self.setIndexOf(hash);
        self.sets[index].addWithHash(entryValue, hash)
    }

    pub fn addAll(&mut self, entryValues: &[i64]) -> HtsResult<()> {
        for &entry in entryValues { self.add(entry)?; }
        Ok(())
    }

    pub fn size(&self) -> i64 {
        self.sets.iter().map(|set| i64::from(set.size())).sum()
    }

    pub fn getSets(&self) -> &[LongHopscotchSet] {
        &self.sets
    }

    pub fn capacity(&self) -> i64 {
        self.sets.iter().map(LongHopscotchSet::capacity).sum()
    }

    pub fn contains(&self, key: i64) -> bool {
        let hash = LongHopscotchSet::longHash(key);
        self.sets[self.setIndexOf(hash)].containsWithHash(key, hash)
    }

    pub fn containsAll(&self, vals: &[i64]) -> bool {
        vals.iter().all(|&key| self.contains(key))
    }

    pub fn iterator(&self) -> impl LongIterator + '_ {
        LargeLongHopscotchSetIterator { values: self.iter().peekable() }
    }

    pub fn iter(&self) -> impl Iterator<Item = i64> + '_ {
        self.sets.iter().flat_map(|set| set.iter())
    }

    pub fn remove(&mut self, key: i64) -> HtsResult<bool> {
        let hash = LongHopscotchSet::longHash(key);
        let index = self.setIndexOf(hash);
        self.sets[index].removeWithHash(key, hash)
    }

    pub fn removeAll(&mut self, set: &[i64]) -> HtsResult<bool> {
        let mut result = false;
        for &key in set { result |= self.remove(key)?; }
        Ok(result)
    }

    pub fn isEmpty(&self) -> bool {
        self.sets.iter().all(LongHopscotchSet::isEmpty)
    }

    fn setIndexOf(&self, hash: i32) -> usize {
        // Java Integer.remainderUnsigned at this level. Each partition
        // uses a signed remainder corrected to a non-negative index.
        (hash as u32 % self.sets.len() as u32) as usize
    }

    pub fn equals(&self, that: &Self) -> bool {
        // Java compares the partition lists, even for identical key sets.
        self == that
    }

    pub fn hashCode(&self) -> i32 {
        self.sets.iter().fold(0i32, |sum, set| sum.wrapping_add(set.hashCode()))
    }
}

struct LargeLongHopscotchSetIterator<I: Iterator<Item = i64>> {
    values: Peekable<I>,
}

impl<I: Iterator<Item = i64>> LongIterator for LargeLongHopscotchSetIterator<I> {
    fn hasNext(&mut self) -> bool {
        self.values.peek().is_some()
    }

    fn next(&mut self) -> HtsResult<i64> {
        self.values.next().ok_or_else(|| Failure(3,
            "java.util.NoSuchElementException: LargeLongHopscotchSetIterator is exhausted.".into()))
    }
}

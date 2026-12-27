//! A Java int used to enumerate small subsets in the PDHMM event search.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::lang::object::{JavaEq, JavaHash};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SmallBitSet {
    bits: i32,
}

impl SmallBitSet {
    pub const MAX_ELEMENTS: i32 = 30;

    pub fn new() -> Self {
        Self::default()
    }
    pub fn copy(&self) -> Self {
        *self
    }

    /// The collection constructor also handles one, two and three elements.
    pub fn fromElements(elements: impl IntoIterator<Item = i32>) -> HtsResult<Self> {
        let mut result = Self::new();
        for e in elements {
            result.add(Self::validateElement(e)?);
        }
        Ok(result)
    }

    pub fn fullSet(numElements: i32) -> HtsResult<Self> {
        // Upstream validates the count itself as an index.
        Ok(Self {
            bits: Self::elementIndex(Self::validateElement(numElements)?) - 1,
        })
    }

    pub fn increment(&mut self) -> &mut Self {
        self.bits = self.bits.wrapping_add(1);
        self
    }
    pub fn decrement(&mut self) -> &mut Self {
        self.bits = self.bits.wrapping_sub(1);
        self
    }
    pub fn index(&self) -> i32 {
        self.bits
    }

    pub fn intersection(&self, other: &Self) -> Self {
        Self {
            bits: self.bits & other.bits,
        }
    }
    pub fn union(&self, other: &Self) -> Self {
        Self {
            bits: self.bits | other.bits,
        }
    }
    pub fn contains(&self, other: &Self) -> bool {
        self.bits & other.bits == other.bits
    }

    pub fn add(&mut self, element: i32) {
        self.bits |= Self::elementIndex(element);
    }
    pub fn remove(&mut self, element: i32) {
        self.bits &= !Self::elementIndex(element);
    }
    pub fn flip(&mut self, element: i32) {
        self.bits ^= Self::elementIndex(element);
    }
    pub fn get(&self, element: i32) -> bool {
        self.bits & Self::elementIndex(element) != 0
    }

    pub fn stream(&self, capacity: i32) -> impl Iterator<Item = i32> + '_ {
        (0..capacity).filter(|&i| self.get(i))
    }

    pub fn isEmpty(&self) -> bool {
        self.bits == 0
    }
    pub fn hasElementGreaterThan(&self, element: i32) -> bool {
        self.bits >= Self::elementIndex(element)
    }

    fn elementIndex(element: i32) -> i32 {
        // Java masks shift distances to five bits, even on the unchecked paths.
        1i32.wrapping_shl(element as u32)
    }
    pub fn equals(&self, other: &Self) -> bool {
        self.bits == other.bits
    }
    pub fn hashCode(&self) -> i32 {
        self.bits
    }

    fn validateElement(element: i32) -> HtsResult<i32> {
        if (0..Self::MAX_ELEMENTS).contains(&element) {
            Ok(element)
        } else {
            Err(Failure(3,"java.lang.IllegalArgumentException: Element indices must be non-negative and less than max capacity of SmallBitSet.".into()))
        }
    }
}
impl JavaEq for SmallBitSet {
    fn java_equals(&self, other: &Self) -> bool {
        self.equals(other)
    }
}
impl JavaHash for SmallBitSet {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}

//! Counted entries in natural key order. The Java implementation sorts a
//! snapshot of its keys for iteration and for display.
#![allow(non_snake_case)]
use std::{
    collections::{btree_map, BTreeMap},
    fmt::{Display, Write},
};

#[derive(Clone)]
pub struct CompressedDataList<T> {
    valueCounts: BTreeMap<T, i32>,
}

impl<T> Default for CompressedDataList<T> {
    fn default() -> Self {
        Self {
            valueCounts: BTreeMap::new(),
        }
    }
}

impl<T: Ord> CompressedDataList<T> {
    pub fn getValueCounts(&self) -> &BTreeMap<T, i32> {
        &self.valueCounts
    }

    pub fn getValueCountsMut(&mut self) -> &mut BTreeMap<T, i32> {
        &mut self.valueCounts
    }

    pub fn isEmpty(&self) -> bool {
        self.valueCounts.is_empty()
    }

    pub fn addOne(&mut self, val: T) {
        self.add(val, 1);
    }

    pub fn add(&mut self, val: T, count: i32) {
        let current = self.valueCounts.entry(val).or_default();
        *current = current.wrapping_add(count);
    }

    pub fn addList(&mut self, obj: &Self)
    where
        T: Clone,
    {
        for (key, &count) in &obj.valueCounts {
            self.add(key.clone(), count);
        }
    }

    /// Java permits list.add(list). Each existing entry is visited once
    /// and its count is replaced without removing the key, even on overflow.
    pub fn addSelf(&mut self) {
        for count in self.valueCounts.values_mut() {
            *count = count.wrapping_add(*count);
        }
    }

    pub fn iterator(&self) -> CountIterator<'_, T> {
        let mut keys = self.valueCounts.iter();
        let current = keys.next();
        CountIterator {
            keys,
            current,
            index: 0,
        }
    }

    pub fn toString(&self) -> String
    where
        T: Display,
    {
        self.toStringWith(|v| v.to_string())
    }

    /// A Java-compatible key formatter may be supplied for types whose
    /// Display implementation differs from Object.toString().
    pub fn toStringWith(&self, mut format: impl FnMut(&T) -> String) -> String {
        let mut out = String::new();
        for (k, n) in &self.valueCounts {
            if !out.is_empty() {
                out.push(',');
            }
            write!(out, "{},{n}", format(k)).expect("writing to String");
        }
        out
    }
}

/// Java's anonymous iterator retains its last key after exhaustion.
/// hasNext gates ordinary Rust iteration, including for empty lists.
pub struct CountIterator<'a, T> {
    keys: btree_map::Iter<'a, T, i32>,
    current: Option<(&'a T, &'a i32)>,
    index: i32,
}

impl<'a, T> CountIterator<'a, T> {
    pub fn hasNext(&self) -> bool {
        self.current
            .is_some_and(|(_, size)| self.keys.len() != 0 || self.index < *size)
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Option<&'a T> {
        let (key, size) = self.current?;
        self.index = self.index.wrapping_add(1);
        if self.index == *size && self.keys.len() != 0 {
            self.current = self.keys.next();
            self.index = 0;
        }
        Some(key)
    }

    pub fn remove(&mut self) -> crate::failure::HtsResult<()> {
        Err(crate::failure::Failure(
            3,
            "java.lang.UnsupportedOperationException".into(),
        ))
    }
}

pub struct Values<'a, T>(CountIterator<'a, T>);

impl<'a, T> Iterator for Values<'a, T> {
    type Item = &'a T;
    fn next(&mut self) -> Option<Self::Item> {
        if self.0.hasNext() {
            self.0.next()
        } else {
            None
        }
    }
}

impl<'a, T: Ord> IntoIterator for &'a CompressedDataList<T> {
    type Item = &'a T;
    type IntoIter = Values<'a, T>;
    fn into_iter(self) -> Self::IntoIter {
        Values(self.iterator())
    }
}

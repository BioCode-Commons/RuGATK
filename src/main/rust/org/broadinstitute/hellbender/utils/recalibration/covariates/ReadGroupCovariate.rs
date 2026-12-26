//! Read group keys for BaseRecalibrator and ApplyBQSR.
#![allow(non_snake_case)]

use std::collections::{hash_map::Entry, HashMap};
use std::fmt;
use std::hash::Hash;

pub const MISSING_READ_GROUP_KEY: i32 = -1;

/// Identifiers compare by Java String content. A key may also represent Java null.
/// The reverse table retains the first occurrence of each identifier.
pub struct ReadGroupCovariate<T> {
    readGroupLookupTable: HashMap<T, i32>,
    readGroupReverseLookupTable: Vec<T>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct MissingKey(pub i32);

impl fmt::Display for MissingKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "missing key {}", self.0)
    }
}

impl std::error::Error for MissingKey {}

/// HTSJDK supplies the platform unit. GATK only calls getId if PU is null.
pub fn getReadGroupIdentifier<T, E>(
    platformUnit: Option<T>,
    getId: impl FnOnce() -> Result<T, E>,
) -> Result<T, E> {
    match platformUnit {
        Some(pu) => Ok(pu),
        None => getId(),
    }
}

/// Header order and duplicate identifiers are observable in this list.
pub fn getReadGroupIDs<R, T, E>(
    readGroups: impl IntoIterator<Item = R>,
    getReadGroupIdentifier: impl FnMut(R) -> Result<T, E>,
) -> Result<Vec<T>, E> {
    readGroups.into_iter().map(getReadGroupIdentifier).collect()
}

impl<T: Eq + Hash + Clone> ReadGroupCovariate<T> {
    pub fn new(readGroups: impl IntoIterator<Item = T>) -> Self {
        let mut readGroupLookupTable = HashMap::new();
        let mut readGroupReverseLookupTable = Vec::new();
        for rg in readGroups {
            if let Entry::Vacant(entry) = readGroupLookupTable.entry(rg) {
                let nextId = readGroupReverseLookupTable.len() as i32;
                readGroupReverseLookupTable.push(entry.key().clone());
                entry.insert(nextId);
            }
        }
        Self {
            readGroupLookupTable,
            readGroupReverseLookupTable,
        }
    }

    fn keyForReadGroup(&self, readGroupIdentifier: &T) -> i32 {
        self.readGroupLookupTable
            .get(readGroupIdentifier)
            .copied()
            .unwrap_or(MISSING_READ_GROUP_KEY)
    }

    pub fn keyFromValue(&self, value: &T) -> i32 {
        self.keyForReadGroup(value)
    }

    pub fn formatKey(&self, key: i32) -> Result<&T, MissingKey> {
        self.readGroupReverseLookupTable
            .get(key as usize)
            .ok_or(MissingKey(key))
    }

    pub fn maximumKeyValue(&self) -> i32 {
        (self.readGroupLookupTable.len() as i32).wrapping_sub(1)
    }

    /// All three event types receive the key even when recordIndelValues is false.
    pub fn recordValues<E>(
        &self,
        readGroupIdentifier: &T,
        readLength: impl FnOnce() -> Result<i32, E>,
        _recordIndelValues: bool,
        mut addCovariate: impl FnMut(i32, i32, i32, i32) -> Result<(), E>,
    ) -> Result<(), E> {
        let key = self.keyForReadGroup(readGroupIdentifier);
        for offset in 0..readLength()? {
            addCovariate(key, key, key, offset)?;
        }
        Ok(())
    }
}

impl<T: Eq + Hash + Clone> crate::covariate::Covariate<T> for ReadGroupCovariate<T> {
    const CLASS_NAME: &'static str = stringify!(ReadGroupCovariate);
    type Value = T;
    type Key = i32;
    type Formatted<'a> = Result<&'a T, MissingKey> where Self: 'a;

    fn recordValues<R: crate::standard_covariate_list::StandardRead<T>>(
        &self,
        read: &mut R,
        recordIndelValues: bool,
        add: impl FnMut(i32, i32, i32, i32) -> Result<(), R::Error>,
    ) -> Result<(), R::Error> {
        let id = read.group_identifier()?;
        self.recordValues(&id, || read.length(), recordIndelValues, add)
    }

    fn formatKey(&self, key: i32) -> Self::Formatted<'_> {
        self.formatKey(key)
    }
    fn keyFromValue(&self, value: &Self::Value) -> Self::Key {
        self.keyFromValue(value)
    }
    fn maximumKeyValue(&self) -> i32 {
        self.maximumKeyValue()
    }
}

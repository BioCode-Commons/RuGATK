//! GATK hopscotch table framing inside a single Kryo writeObject/readObject.
//! The top-level reference marker, if enabled, is separate from the entries.
//! GATK disables reference tracking while visiting the entries. Class IDs
//! still use Kryo's name cache until the outer object is complete.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    hopscotch_collection::{HopscotchCollection, HopscotchEntry, LOAD_FACTOR},
    sam_record_serializer::readString,
    sv_read_metadata::KryoOutput,
};
use std::io::{Read, Write};

/// A homogeneous collection of an unregistered class using DefaultSerializer.
/// The payload methods do not write reference or class markers.
pub trait SparkElement: Eq + Sized {
    const CLASS: &'static str;
    fn hashCode(&self) -> i32;
    fn serialize(&self, out: &mut impl Write) -> HtsResult<()>;
    fn deserialize(input: &mut impl Read) -> HtsResult<Self>;
}

pub(crate) fn ioFailure(error: std::io::Error) -> Failure {
    if error.kind() == std::io::ErrorKind::UnexpectedEof {
        Failure(3, "com.esotericsoftware.kryo.KryoException: Buffer underflow.".into())
    } else {
        Failure(3, error.to_string())
    }
}

pub(crate) fn readInt(input: &mut impl Read) -> HtsResult<i32> {
    let mut bytes = [0; 4];
    input.read_exact(&mut bytes).map_err(ioFailure)?;
    Ok(i32::from_be_bytes(bytes))
}

fn unsupported() -> Failure {
    Failure(69, "Unsupported Kryo hopscotch collection layout.".into())
}

// The Collection constructor sizes the table before calling addAll.
// Insertion order and each concrete collection's collision rule matter.
pub(crate) fn collectEntries<T, C>(
    entries: impl ExactSizeIterator<Item = T>,
    build: impl FnOnce(i32) -> C,
    add: impl Fn(&mut C, T) -> HtsResult<bool>,
) -> HtsResult<C> {
    let mut result = build(i32::try_from(entries.len()).map_err(|_| unsupported())?);
    for entry in entries {
        add(&mut result, entry)?;
    }
    Ok(result)
}

pub(crate) fn serialize<'a, T: SparkElement + 'a>(
    output: &mut impl Write,
    references: bool,
    capacity: usize,
    size: usize,
    entries: impl Iterator<Item = &'a T>,
) -> HtsResult<()> {
    if references {
        output.write_all(&[1]).map_err(ioFailure)?;
    }
    output.write_all(&(capacity as i32).to_be_bytes()).map_err(ioFailure)?;
    output.write_all(&(size as i32).to_be_bytes()).map_err(ioFailure)?;
    for (i, entry) in entries.enumerate() {
        // DefaultClassResolver.NAME + 2, followed by name ID 0 for the
        // sole entry class. Only its first occurrence includes the name.
        output.write_all(&[1, 0]).map_err(ioFailure)?;
        if i == 0 {
            let mut names = KryoOutput::new(&mut *output);
            names.writeString(Some(T::CLASS)).map_err(ioFailure)?;
            names.flush().map_err(ioFailure)?;
        }
        entry.serialize(output)?;
    }
    Ok(())
}

pub(crate) fn deserialize<T: SparkElement, C>(
    input: &mut impl Read,
    references: bool,
    maxCapacity: usize,
    build: impl FnOnce(i32) -> C,
    add: impl Fn(&mut C, T) -> HtsResult<bool>,
) -> HtsResult<C> {
    if references {
        let mut marker = [0];
        input.read_exact(&mut marker).map_err(ioFailure)?;
        if marker != [1] {
            return Err(unsupported());
        }
    }
    let capacity = readInt(input)?;
    let count = readInt(input)?;
    // Bound allocation by the caller's limit before building a sparse table.
    if capacity < 0 || capacity as usize > maxCapacity || count < 0 || count > capacity {
        return Err(unsupported());
    }
    let mut result = build((f64::from(capacity) * LOAD_FACTOR) as i32);
    for i in 0..count {
        let mut marker = [0; 2];
        input.read_exact(&mut marker).map_err(ioFailure)?;
        if marker != [1, 0] || (i == 0 && readString(input)?.as_deref() != Some(T::CLASS)) {
            return Err(unsupported());
        }
        add(&mut result, T::deserialize(input)?)?;
    }
    Ok(result)
}

// In the plain collection and set the key is the whole element. The maps
// instead use the key exposed by the element's own HopscotchEntry impl.
struct Element<T>(T);
impl<T: SparkElement> HopscotchEntry for Element<T> {
    type Key = T;
    fn toKey(&self) -> &T { &self.0 }
    fn keyHash(key: &T) -> i32 { key.hashCode() }
}

pub struct HopscotchCollectionSpark<T: SparkElement>(HopscotchCollection<Element<T>>);
impl<T: SparkElement> HopscotchCollectionSpark<T> {
    pub fn new(capacity: i32) -> Self {
        Self(HopscotchCollection::new(capacity))
    }
    pub fn fromCollection(entries: impl ExactSizeIterator<Item = T>) -> HtsResult<Self> {
        collectEntries(entries, Self::new, Self::add)
    }
    pub(crate) fn unique(capacity: i32) -> Self {
        Self(HopscotchCollection::withCollisionTest(capacity, |a, b| a.0 == b.0))
    }
    pub fn add(&mut self, value: T) -> HtsResult<bool> {
        self.0.add(Element(value))
    }
    pub fn size(&self) -> usize { self.0.size() }
    pub fn isEmpty(&self) -> bool { self.0.isEmpty() }
    pub fn capacity(&self) -> usize { self.0.capacity() }
    pub fn clear(&mut self) { self.0.clear(); }
    pub fn contains(&self, key: &T) -> bool { self.0.contains(key) }
    pub fn find(&self, key: &T) -> Option<&T> {
        self.0.find(key).map(|entry| &entry.0)
    }
    pub fn findEach<'a>(&'a self, key: &'a T) -> impl Iterator<Item = &'a T> {
        self.0.findEach(key).map(|entry| &entry.0)
    }
    pub fn take(&mut self, key: &T) -> Option<T> {
        self.0.take(key).map(|entry| entry.0)
    }
    pub fn remove(&mut self, key: &T) -> bool { self.0.remove(key) }
    pub fn iterator(&self) -> impl Iterator<Item = &T> {
        self.0.iterator().map(|value| &value.0)
    }
    pub fn chainHeads(&self) -> impl Iterator<Item = &T> {
        self.0.chainHeads().map(|value| &value.0)
    }
    pub fn squatters(&self) -> impl Iterator<Item = &T> {
        self.0.squatters().map(|value| &value.0)
    }
    pub fn serialize(&self, out: &mut impl Write, references: bool) -> HtsResult<()> {
        serialize(out, references, self.capacity(), self.size(),
                  self.chainHeads().chain(self.squatters()))
    }
    pub fn deserialize(input: &mut impl Read, references: bool, maxCapacity: usize) -> HtsResult<Self> {
        deserialize(input, references, maxCapacity, Self::new, Self::add)
    }
}
impl<T: SparkElement> Default for HopscotchCollectionSpark<T> {
    fn default() -> Self { Self::new(12000) }
}

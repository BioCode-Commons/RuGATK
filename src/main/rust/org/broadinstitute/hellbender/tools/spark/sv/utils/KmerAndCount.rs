//! A mutable count whose identity is the underlying SVKmerLong.
#![allow(non_snake_case)]

use crate::sv_kmer::SVKmer;
use crate::sv_kmer_long::SVKmerLong;
use std::hash::{Hash, Hasher};

#[derive(Clone, Debug)]
pub struct KmerAndCount {
    kmer: SVKmerLong,
    count: i32,
}

impl KmerAndCount {
    pub fn withOne(kmer: SVKmerLong) -> Self {
        Self { kmer, count: 1 }
    }

    pub fn new(kmer: SVKmerLong, count: i32) -> Result<Self, String> {
        if count < 0 {
            return Err(format!("initializing count is negative: {count}"));
        }
        Ok(Self { kmer, count })
    }

    pub fn getKey(&self) -> SVKmerLong {
        self.kmer
    }

    pub fn toString(&self, kSize: i32) -> String {
        self.kmer.toString(kSize)
    }

    pub fn getValue(&self) -> i32 {
        self.count
    }

    pub fn setValue(&mut self, count: i32) -> i32 {
        std::mem::replace(&mut self.count, count)
    }

    pub fn grabCount(&self) -> i32 {
        self.count
    }

    pub fn bumpCount(&mut self) {
        self.bumpCountBy(1);
    }

    pub fn bumpCountBy(&mut self, extra: i32) {
        self.count = self.count.wrapping_add(extra);
    }

    pub fn equals(&self, that: &Self) -> bool {
        self.kmer == that.kmer
    }

    pub fn hashCode(&self) -> i32 {
        self.kmer.hashCode()
    }

    pub fn compareTo(&self, that: &Self) -> i32 {
        self.kmer.compareTo(that.kmer)
    }

    /// Kryo writes the two key words followed by a fixed-width signed count.
    pub fn serialize(&self) -> [u8; 20] {
        let mut bytes = [0; 20];
        bytes[..16].copy_from_slice(&self.kmer.serialize());
        bytes[16..].copy_from_slice(&self.count.to_be_bytes());
        bytes
    }

    pub fn deserialize(bytes: [u8; 20]) -> Self {
        // Only the public constructor rejects negative counts. A serialized
        // value may be negative after setValue or integer overflow.
        Self {
            kmer: SVKmerLong::deserialize(bytes[..16].try_into().unwrap()),
            count: i32::from_be_bytes(bytes[16..].try_into().unwrap()),
        }
    }
}

impl PartialEq for KmerAndCount {
    fn eq(&self, other: &Self) -> bool {
        self.equals(other)
    }
}

impl Eq for KmerAndCount {}

impl Hash for KmerAndCount {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.kmer.hash(state);
    }
}

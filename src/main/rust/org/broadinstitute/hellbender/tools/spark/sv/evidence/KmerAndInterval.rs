//! An immutable association between an SV k-mer and a breakpoint interval.
#![allow(non_snake_case)]

use crate::sv_kmer::SVKmer;
use crate::sv_kmer_long::SVKmerLong;
use std::hash::{Hash, Hasher};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct KmerAndInterval {
    kmer: SVKmerLong,
    intervalId: i32,
}

impl KmerAndInterval {
    pub fn new(kmer: SVKmerLong, intervalId: i32) -> Self {
        Self { kmer, intervalId }
    }

    pub fn getKey(&self) -> SVKmerLong {
        self.kmer
    }

    pub fn toString(&self, kSize: i32) -> String {
        self.kmer.toString(kSize)
    }

    pub fn getValue(&self) -> i32 {
        self.intervalId
    }

    pub fn setValue(&self, _value: i32) -> Result<i32, &'static str> {
        Err("Can't set KmerAndInterval.intervalId")
    }

    pub fn equals(&self, that: &Self) -> bool {
        self == that
    }

    pub fn getIntervalId(&self) -> i32 {
        self.intervalId
    }

    // The Java class overrides equals but inherits hashCode and compareTo.
    // Equal keys in different intervals compare as zero, so this comparison
    // cannot serve as Rust Ord for the complete entry.
    pub fn hashCode(&self) -> i32 {
        self.kmer.hashCode()
    }

    pub fn compareTo(&self, that: &Self) -> i32 {
        self.kmer.compareTo(that.kmer)
    }

    pub fn serialize(&self) -> [u8; 20] {
        let mut bytes = [0; 20];
        bytes[..16].copy_from_slice(&self.kmer.serialize());
        bytes[16..].copy_from_slice(&self.intervalId.to_be_bytes());
        bytes
    }

    pub fn deserialize(bytes: [u8; 20]) -> Self {
        Self {
            kmer: SVKmerLong::deserialize(bytes[..16].try_into().unwrap()),
            intervalId: i32::from_be_bytes(bytes[16..].try_into().unwrap()),
        }
    }
}

impl Hash for KmerAndInterval {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.kmer.hash(state);
    }
}

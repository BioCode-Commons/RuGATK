//! Reference shard containing the start of a location.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::Locatable,
};
use rupicard_jdk::java::lang::object::{JavaEq, JavaHash};
use std::fmt;

pub const REFERENCE_SHARD_SIZE: i32 = 10_000;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct ReferenceShard<'a> {
    shardNumber: i32,
    contig: &'a str,
}

impl<'a> ReferenceShard<'a> {
    pub fn new(shardNumber: i32, contig: &'a str) -> Self {
        Self {
            shardNumber,
            contig,
        }
    }

    pub fn getContig(&self) -> &'a str {
        self.contig
    }

    pub fn getShardNumber(&self) -> i32 {
        self.shardNumber
    }

    pub fn hashCode(&self) -> i32 {
        self.shardNumber
            .wrapping_mul(5779)
            .wrapping_add(self.contig.java_hash())
    }

    // Shard boundaries are exact multiples of the width in one-based coordinates.
    pub fn getShardNumberFromInterval(location: &'a dyn Locatable) -> HtsResult<Self> {
        let shardNumber = location.getStart() / REFERENCE_SHARD_SIZE;
        let contig = location.getContig().ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            )
        })?;
        Ok(Self::new(shardNumber, contig))
    }
}

impl fmt::Display for ReferenceShard<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "ReferenceShard{{shardNumber={}, contig='{}'}}",
            self.shardNumber, self.contig
        )
    }
}

impl JavaHash for ReferenceShard<'_> {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}

impl JavaEq for ReferenceShard<'_> {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}

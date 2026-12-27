//! All variant shards intersecting a location.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::Locatable,
};
use rupicard_jdk::java::lang::object::{JavaEq, JavaHash};
use std::fmt;

pub const VARIANT_SHARDSIZE: i32 = 1_000;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct VariantShard<'a> {
    shardNumber: i32,
    contig: &'a str,
}

impl<'a> VariantShard<'a> {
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
    pub fn getVariantShardsFromInterval(location: &'a dyn Locatable) -> HtsResult<Vec<Self>> {
        let contig = location.getContig().ok_or_else(|| Failure(
            3,
            "org.broadinstitute.hellbender.exceptions.GATKException: getVariantShardsFromInterval requires locations to be mapped".into(),
        ))?;
        let startShard = location.getStart() / VARIANT_SHARDSIZE;
        let endShard = location.getEnd() / VARIANT_SHARDSIZE;
        Ok((startShard..=endShard)
            .map(|i| Self::new(i, contig))
            .collect())
    }
}

impl fmt::Display for VariantShard<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "VariantShard{{shardNumber={}, contig='{}'}}",
            self.shardNumber, self.contig
        )
    }
}

impl JavaHash for VariantShard<'_> {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}

impl JavaEq for VariantShard<'_> {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}

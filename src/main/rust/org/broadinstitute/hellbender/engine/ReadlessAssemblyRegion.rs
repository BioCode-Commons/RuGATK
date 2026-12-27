//! A readless region has a shard boundary plus the active flag. Its
//! identity does not change when switching to the padded coordinates.
#![allow(non_snake_case)]
use crate::{assembly_region::AssemblyRegion, failure::HtsResult, shard_boundary::ShardBoundary};
use rupicard_jdk::java::lang::object::{JavaEq, JavaHash};
use std::ops::Deref;
#[derive(Clone)]
pub struct ReadlessAssemblyRegion {
    boundary: ShardBoundary,
    active: bool,
    padded: bool,
}
impl ReadlessAssemblyRegion {
    pub fn new<A, R>(assemblyRegion: &AssemblyRegion<A, R>) -> HtsResult<Self> {
        Ok(Self {
            boundary: ShardBoundary::new(
                assemblyRegion.getSpan().clone(),
                assemblyRegion.getPaddedSpan().clone(),
            )?,
            active: assemblyRegion.isActive(),
            padded: false,
        })
    }
    pub fn isActive(&self) -> bool {
        self.active
    }
    pub fn paddedShardBoundary(mut self) -> Self {
        if !self.padded {
            self.boundary = self.boundary.paddedShardBoundary();
            self.padded = true;
        }
        self
    }
    pub fn equals(&self, other: &Self) -> bool {
        self.boundary == other.boundary && self.active == other.active
    }
    pub fn hashCode(&self) -> i32 {
        31_i32
            .wrapping_add(self.boundary.hashCode())
            .wrapping_mul(31)
            .wrapping_add(if self.active { 1231 } else { 1237 })
    }
    pub fn toString(&self) -> String {
        format!(
            "ReadlessAssemblyRegion{{isActive={}, interval={}, paddedSpan={}, padded={}}}",
            self.active,
            self.getInterval(),
            self.getPaddedSpan(),
            self.padded
        )
    }
}
impl Deref for ReadlessAssemblyRegion {
    type Target = ShardBoundary;
    fn deref(&self) -> &Self::Target {
        &self.boundary
    }
}
impl PartialEq for ReadlessAssemblyRegion {
    fn eq(&self, other: &Self) -> bool {
        self.equals(other)
    }
}
impl Eq for ReadlessAssemblyRegion {}
impl JavaHash for ReadlessAssemblyRegion {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}
impl JavaEq for ReadlessAssemblyRegion {
    fn java_equals(&self, other: &Self) -> bool {
        self.equals(other)
    }
}

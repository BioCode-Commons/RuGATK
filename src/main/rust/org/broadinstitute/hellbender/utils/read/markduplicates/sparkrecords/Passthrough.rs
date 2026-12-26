//! A group of non-primary alignments or a mapped end whose mate was not traversed.
#![allow(non_snake_case)]
use super::{KeyForFragment, Type};
use crate::reads_key::hashKeyForPassthroughRead;

#[derive(Clone, Copy)]
pub struct Passthrough<'a> {
    name: &'a str,
    partitionIndex: usize,
}

impl<'a> Passthrough<'a> {
    pub fn new(name: &'a str, partitionIndex: usize) -> Self {
        Self { name, partitionIndex }
    }

    pub fn getType(&self) -> Type {
        Type::PASSTHROUGH
    }

    pub fn getName(&self) -> &'a str {
        self.name
    }

    pub fn getPartitionIndex(&self) -> usize {
        self.partitionIndex
    }

    /// The transient Java key is only for shuffling. Local execution can
    /// route the record to its partition without hashing or copying the name.
    pub fn key(&self) -> KeyForFragment {
        hashKeyForPassthroughRead(self.name)
    }
}

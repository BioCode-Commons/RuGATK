//! Minimal variant interface with 1-based, inclusive reference coordinates.
#![allow(non_snake_case)]

use ruhtsjdk::htsjdk::samtools::util::Locatable;

pub trait GATKVariant: Locatable {
    fn isSnp(&self) -> bool;
    fn isIndel(&self) -> bool;
}

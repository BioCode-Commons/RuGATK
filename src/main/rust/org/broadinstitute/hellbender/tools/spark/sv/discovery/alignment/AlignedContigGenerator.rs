//! Local counterpart of the Spark driver interface.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, sv_aligned_contig::AlignedContig};

pub trait AlignedContigGenerator {
    fn getAlignedContigs(&self) -> HtsResult<Vec<AlignedContig>>;
}

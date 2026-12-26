//! Copy-number metadata with SAM header representation.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Type {
    SAMPLE,
    LOCATABLE,
    SAMPLE_LOCATABLE,
}

pub trait Metadata {
    fn toHeader(&self) -> SAMFileHeader;
}

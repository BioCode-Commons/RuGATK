#![allow(non_snake_case)]
use crate::copy_number_metadata::Metadata;
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

pub trait LocatableMetadata: Metadata {
    fn getSequenceDictionary(&self) -> &SAMSequenceDictionary;
}

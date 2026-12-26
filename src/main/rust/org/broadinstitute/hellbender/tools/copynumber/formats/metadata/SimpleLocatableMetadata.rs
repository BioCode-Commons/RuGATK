#![allow(non_snake_case)]
use crate::{copy_number_metadata::Metadata, locatable_metadata::LocatableMetadata};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceDictionary};

#[derive(Clone, Debug)]
pub struct SimpleLocatableMetadata {
    sequenceDictionary: SAMSequenceDictionary,
}

impl SimpleLocatableMetadata {
    pub fn new(sequenceDictionary: SAMSequenceDictionary) -> Self {
        Self { sequenceDictionary }
    }

    pub fn fromMetadata(metadata: &impl LocatableMetadata) -> Self {
        Self::new(metadata.getSequenceDictionary().clone())
    }

    pub fn hashCode(&self) -> i32 {
        self.sequenceDictionary.hashCode()
    }
}

impl Metadata for SimpleLocatableMetadata {
    fn toHeader(&self) -> SAMFileHeader {
        SAMFileHeader::withSequenceDictionary(self.sequenceDictionary.clone())
    }
}

impl LocatableMetadata for SimpleLocatableMetadata {
    fn getSequenceDictionary(&self) -> &SAMSequenceDictionary {
        &self.sequenceDictionary
    }
}

impl PartialEq for SimpleLocatableMetadata {
    fn eq(&self, other: &Self) -> bool {
        self.sequenceDictionary
            .isSameDictionary(Some(&other.sequenceDictionary))
            .unwrap_or(false)
    }
}

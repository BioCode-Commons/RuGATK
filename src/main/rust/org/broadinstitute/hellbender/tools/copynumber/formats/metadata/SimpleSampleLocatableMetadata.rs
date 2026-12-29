//! SampleLocatableMetadata for tables with a native SAM dictionary.
#![allow(non_snake_case)]
use crate::{
    copy_number_metadata::Metadata, copy_number_sample_metadata::SampleMetadata,
    failure::HtsResult, locatable_metadata::LocatableMetadata,
    sample_locatable_metadata::SampleLocatableMetadata,
    simple_locatable_metadata::SimpleLocatableMetadata,
    simple_sample_metadata::SimpleSampleMetadata,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceDictionary};

#[derive(Clone, Debug, PartialEq)]
pub struct SimpleSampleLocatableMetadata {
    sampleMetadata: SimpleSampleMetadata,
    locatableMetadata: SimpleLocatableMetadata,
}

impl SimpleSampleLocatableMetadata {
    pub fn new(sampleName: &str, dictionary: SAMSequenceDictionary) -> HtsResult<Self> {
        Ok(Self::fromParts(
            SimpleSampleMetadata::new(sampleName)?,
            dictionary,
        ))
    }

    pub(crate) fn fromParts(
        sampleMetadata: SimpleSampleMetadata,
        dictionary: SAMSequenceDictionary,
    ) -> Self {
        Self {
            sampleMetadata,
            locatableMetadata: SimpleLocatableMetadata::new(dictionary),
        }
    }

    pub fn hashCode(&self) -> i32 {
        self.sampleMetadata
            .hashCode()
            .wrapping_mul(31)
            .wrapping_add(self.locatableMetadata.hashCode())
    }
}

impl SampleLocatableMetadata for SimpleSampleLocatableMetadata {}

impl SampleMetadata for SimpleSampleLocatableMetadata {
    fn getSampleName(&self) -> &str {
        self.sampleMetadata.getSampleName()
    }
}

impl LocatableMetadata for SimpleSampleLocatableMetadata {
    fn getSequenceDictionary(&self) -> &SAMSequenceDictionary {
        self.locatableMetadata.getSequenceDictionary()
    }
}

impl Metadata for SimpleSampleLocatableMetadata {
    fn toHeader(&self) -> SAMFileHeader {
        let mut header = self.sampleMetadata.toHeader();
        header.setSequenceDictionary(self.getSequenceDictionary().clone());
        header
    }
}

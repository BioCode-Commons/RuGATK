#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument, copy_number_metadata::Metadata,
    copy_number_sample_metadata::SampleMetadata, failure::HtsResult,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMReadGroupRecord};

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SimpleSampleMetadata {
    sampleName: String,
}

impl SimpleSampleMetadata {
    pub fn new(sampleName: &str) -> HtsResult<Self> {
        if sampleName.is_empty() {
            return Err(illegalArgument(
                "The string is empty: string must not be null or empty",
            ));
        }
        Ok(Self {
            sampleName: sampleName.to_owned(),
        })
    }

    pub fn fromHeader(header: &SAMFileHeader) -> HtsResult<Self> {
        let name =
            crate::copy_number_metadata_utils_native::readSampleName(header)?.ok_or_else(|| {
                illegalArgument("The string is null: string must not be null or empty")
            })?;
        Self::new(name)
    }

    pub fn hashCode(&self) -> i32 {
        self.sampleName
            .encode_utf16()
            .fold(0_i32, |s, c| s.wrapping_mul(31).wrapping_add(i32::from(c)))
    }
}

impl SampleMetadata for SimpleSampleMetadata {
    fn getSampleName(&self) -> &str {
        &self.sampleName
    }
}

impl Metadata for SimpleSampleMetadata {
    fn toHeader(&self) -> SAMFileHeader {
        let mut group = SAMReadGroupRecord::new("GATKCopyNumber");
        group.setSample(Some(self.getSampleName()));
        let mut header = SAMFileHeader::new();
        header
            .addReadGroup(group)
            .expect("fresh header has no other read groups");
        header
    }
}

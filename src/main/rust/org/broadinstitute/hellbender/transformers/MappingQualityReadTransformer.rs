//! MappingQualityReadTransformer.java
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) struct MappingQualityReadTransformer {
    pub(crate) fromQuality: i32,
    pub(crate) toQuality: i32,
}

impl MappingQualityReadTransformer {
    pub(crate) fn apply(&self, read: &mut SAMRecord) {
        if read.getMappingQuality() == self.fromQuality {
            read.setMappingQuality(self.toQuality);
        }
    }
}

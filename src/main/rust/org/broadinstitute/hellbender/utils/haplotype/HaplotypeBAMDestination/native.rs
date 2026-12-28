//! Header state shared by HC's haplotype and evidence record writers.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMProgramRecord, SAMReadGroupRecord, SortOrder};
use std::sync::Arc;

const HAPLOTYPE_SAMPLE_TAG: &str = "HC";

pub struct HaplotypeBAMDestination {
    bamOutputHeader: Arc<SAMFileHeader>,
    haplotypeReadGroupID: Option<String>,
}

impl HaplotypeBAMDestination {
    pub fn new(sourceHeader: &SAMFileHeader, haplotypeReadGroupID: Option<&str>) -> Self {
        // The original starts a fresh header. Comments and unrelated @HD
        // fields from the input must not appear in the BAM-out header.
        let mut bamOutputHeader = SAMFileHeader::new();
        bamOutputHeader.setSequenceDictionary(sourceHeader.getSequenceDictionary().clone());
        bamOutputHeader.setSortOrder(SortOrder::coordinate);
        let sourceGroups = sourceHeader.getReadGroups();
        let mut readGroups = Vec::with_capacity(
            sourceGroups.len() + usize::from(haplotypeReadGroupID.is_some()),
        );
        readGroups.extend_from_slice(sourceGroups);
        if let Some(id) = haplotypeReadGroupID {
            let mut rec = SAMReadGroupRecord::new(id);
            rec.setSample(Some(HAPLOTYPE_SAMPLE_TAG));
            rec.setSequencingCenter(Some("BI"));
            readGroups.push(rec);
        }
        bamOutputHeader.setReadGroups(readGroups);
        let sourcePrograms = sourceHeader.getProgramRecords();
        let mut programRecords = Vec::with_capacity(sourcePrograms.len() + 1);
        programRecords.extend_from_slice(sourcePrograms);
        programRecords.push(SAMProgramRecord::new("HaplotypeBAMWriter"));
        bamOutputHeader.setProgramRecords(programRecords);
        Self {
            bamOutputHeader: Arc::new(bamOutputHeader),
            haplotypeReadGroupID: haplotypeReadGroupID.map(str::to_owned),
        }
    }

    pub fn getHaplotypeReadGroupID(&self) -> Option<&str> {
        self.haplotypeReadGroupID.as_deref()
    }

    pub fn getHaplotypeSampleTag(&self) -> &'static str {
        HAPLOTYPE_SAMPLE_TAG
    }

    pub fn getBAMOutputHeader(&self) -> &Arc<SAMFileHeader> {
        &self.bamOutputHeader
    }
}

/// The abstract output hooks. Borrow unmodified evidence until the destination
/// decides whether it must retain a record, and transfer new records directly.
pub trait HaplotypeReadSink {
    fn destination(&self) -> &HaplotypeBAMDestination;
    fn add(
        &mut self,
        read: std::borrow::Cow<'_, ruhtsjdk::htsjdk::samtools::SAMRecord>,
    ) -> crate::failure::HtsResult<()>;
    fn close(&mut self) -> crate::failure::HtsResult<()>;
}

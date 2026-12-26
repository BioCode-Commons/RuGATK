#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
use rupicard_jdk::java::lang::j_str::JStr;

pub struct AnnotatedIntervalHeader {
    contigColumnName: String,
    startColumnName: String,
    endColumnName: String,
    annotations: Vec<JStr>,
    samFileHeader: Option<SAMFileHeader>,
}

impl AnnotatedIntervalHeader {
    pub fn new(
        contig: String,
        start: String,
        end: String,
        annotations: Vec<JStr>,
        header: Option<SAMFileHeader>,
    ) -> Self {
        Self {
            contigColumnName: contig,
            startColumnName: start,
            endColumnName: end,
            annotations,
            samFileHeader: header,
        }
    }
    pub fn getContigColumnName(&self) -> &str {
        &self.contigColumnName
    }
    pub fn getStartColumnName(&self) -> &str {
        &self.startColumnName
    }
    pub fn getEndColumnName(&self) -> &str {
        &self.endColumnName
    }
    pub fn getAnnotations(&self) -> &[JStr] {
        &self.annotations
    }
    pub fn getSamFileHeader(&self) -> Option<&SAMFileHeader> {
        self.samFileHeader.as_ref()
    }
    pub(crate) fn intoSamFileHeader(self) -> Option<SAMFileHeader> {
        self.samFileHeader
    }
}

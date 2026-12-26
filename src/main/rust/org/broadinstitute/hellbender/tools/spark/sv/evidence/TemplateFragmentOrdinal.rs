#![allow(non_snake_case, non_camel_case_types)]
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub(crate) enum TemplateFragmentOrdinal {
    UNPAIRED,
    PAIRED_UNKNOWN,
    PAIRED_FIRST,
    PAIRED_SECOND,
    PAIRED_INTERIOR,
}
impl TemplateFragmentOrdinal {
    pub(crate) fn forRead(read: &SAMRecord) -> Self {
        if !read.getReadPairedFlag() {
            return Self::UNPAIRED;
        }
        match read.getFlags() & 0xc0 {
            0x40 => Self::PAIRED_FIRST,
            0x80 => Self::PAIRED_SECOND,
            0xc0 => Self::PAIRED_INTERIOR,
            _ => Self::PAIRED_UNKNOWN,
        }
    }
    pub(crate) fn nameSuffix(&self) -> &'static str {
        match self {
            Self::UNPAIRED => "",
            Self::PAIRED_UNKNOWN => "/?",
            Self::PAIRED_FIRST => "/1",
            Self::PAIRED_SECOND => "/2",
            Self::PAIRED_INTERIOR => "/0",
        }
    }
}

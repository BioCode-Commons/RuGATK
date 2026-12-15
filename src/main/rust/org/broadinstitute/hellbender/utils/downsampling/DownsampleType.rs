//! Type of read downsampling.
#[allow(non_camel_case_types)]
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum DownsampleType {
    NONE,
    ALL_READS,
    BY_SAMPLE,
}

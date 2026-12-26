//! SplitReadEvidence.java. Coordinates are one-based. The coordinate used for
//! sorting and indexing is the first position, including for paired reads.
#![allow(non_snake_case)]
use crate::{block_compressed_interval_stream::Reader, failure::HtsResult, multi_feature_walker::MultiFeature};
use ruhtsjdk::htsjdk::{samtools::util::Locatable, tribble::Feature};

pub(crate) struct SplitReadEvidence {
    pub(crate) sample: String,
    pub(crate) contig: String,
    pub(crate) position: i32,
    pub(crate) count: i32,
    pub(crate) strand: bool,
}

impl Locatable for SplitReadEvidence {
    fn getContig(&self) -> Option<&str> { Some(&self.contig) }
    fn getStart(&self) -> i32 { self.position }
    fn getEnd(&self) -> i32 { self.position }
}

impl Feature for SplitReadEvidence {}

impl MultiFeature for SplitReadEvidence {
    const NAME: &'static str = "SplitReadEvidence";
    fn decode(line: &str) -> HtsResult<Option<Self>> { crate::sr_codec::native::decode(line) }
    fn decodeBinary(reader: &mut Reader) -> HtsResult<Self> { crate::split_read_evidence_bci_codec::decode(reader) }
}

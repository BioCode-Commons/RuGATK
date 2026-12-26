//! BafEvidence.java. Coordinates are one-based. The coordinate used for
//! sorting and indexing is the first position, including for paired reads.
#![allow(non_snake_case)]
use crate::{block_compressed_interval_stream::Reader, failure::HtsResult, multi_feature_walker::MultiFeature};
use ruhtsjdk::htsjdk::{samtools::util::Locatable, tribble::Feature};

pub(crate) struct BafEvidence {
    pub(crate) sample: String,
    pub(crate) contig: String,
    pub(crate) position: i32,
    pub(crate) value: f64,
}

impl Locatable for BafEvidence {
    fn getContig(&self) -> Option<&str> { Some(&self.contig) }
    fn getStart(&self) -> i32 { self.position }
    fn getEnd(&self) -> i32 { self.position }
}

impl Feature for BafEvidence {}

impl MultiFeature for BafEvidence {
    const NAME: &'static str = "BafEvidence";
    fn decode(line: &str) -> HtsResult<Option<Self>> { crate::baf_codec::native::decode(line) }
    fn decodeBinary(reader: &mut Reader) -> HtsResult<Self> { crate::baf_evidence_bci_codec::decode(reader) }
}

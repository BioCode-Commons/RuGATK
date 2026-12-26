//! DiscordantPairEvidence.java. Coordinates are one-based. The coordinate used for
//! sorting and indexing is the first position, including for paired reads.
#![allow(non_snake_case)]
use crate::{block_compressed_interval_stream::Reader, failure::HtsResult, multi_feature_walker::MultiFeature};
use ruhtsjdk::htsjdk::{samtools::util::Locatable, tribble::Feature};

pub(crate) struct DiscordantPairEvidence {
    pub(crate) sample: String,
    pub(crate) contig: String,
    pub(crate) position: i32,
    pub(crate) startStrand: bool,
    pub(crate) endContig: String,
    pub(crate) endPosition: i32,
    pub(crate) endStrand: bool,
}

impl Locatable for DiscordantPairEvidence {
    fn getContig(&self) -> Option<&str> { Some(&self.contig) }
    fn getStart(&self) -> i32 { self.position }
    fn getEnd(&self) -> i32 { self.position }
}

impl Feature for DiscordantPairEvidence {}

impl MultiFeature for DiscordantPairEvidence {
    const NAME: &'static str = "DiscordantPairEvidence";
    fn decode(line: &str) -> HtsResult<Option<Self>> { crate::pe_codec::native::decode(line) }
    fn decodeBinary(reader: &mut Reader) -> HtsResult<Self> { crate::discordant_pair_evidence_bci_codec::decode(reader) }
}

impl crate::abstract_evidence_sort_merger::PointEvidence for DiscordantPairEvidence {
    fn getSample(&self) -> &str { &self.sample }
    fn encode(&self, output: &mut String) { crate::pe_codec::native::encode(self, output); }
    fn encodeBinary(&self, writer: &mut crate::block_compressed_interval_stream::Writer)
        -> crate::failure::HtsResult<()>
    {
        crate::discordant_pair_evidence_bci_codec::encode(self, writer)
    }
    const DIRECT: bool = true;
}

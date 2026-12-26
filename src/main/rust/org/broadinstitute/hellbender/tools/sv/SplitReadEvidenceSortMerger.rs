//! SplitReadEvidenceSortMerger.java. AbstractEvidenceSortMerger provides the
//! sample ordering and duplicate errors shared by the point evidence codecs.
#![allow(non_snake_case)]
use crate::split_read_evidence::SplitReadEvidence;

impl crate::abstract_evidence_sort_merger::PointEvidence for SplitReadEvidence {
    fn getSample(&self) -> &str { &self.sample }
    fn encode(&self, output: &mut String) { crate::sr_codec::native::encode(self, output); }
    fn encodeBinary(&self, writer: &mut crate::block_compressed_interval_stream::Writer)
        -> crate::failure::HtsResult<()>
    {
        crate::split_read_evidence_bci_codec::encode(self, writer)
    }
    fn compare(&self, other:&Self) -> std::cmp::Ordering {
        self.sample.encode_utf16().cmp(other.sample.encode_utf16())
            .then_with(||self.strand.cmp(&other.strand))
    }
    fn complain(&self) -> crate::failure::Failure {
        let strand=if self.strand { "right" } else { "left" };
        crate::variant_walker::native::user(format!(
            "Two instances of SplitReadEvidence for sample {} at {}:{} {strand}",self.sample,self.contig,self.position))
    }
}

//! SiteDepthSortMerger.java. AbstractEvidenceSortMerger provides the
//! sample ordering and duplicate errors shared by the point evidence codecs.
#![allow(non_snake_case)]
use crate::site_depth::SiteDepth;

impl crate::abstract_evidence_sort_merger::PointEvidence for SiteDepth {
    fn getSample(&self) -> &str { &self.sample }
    fn encode(&self, output: &mut String) { crate::sd_codec::native::encode(self, output); }
    fn encodeBinary(&self, writer: &mut crate::block_compressed_interval_stream::Writer)
        -> crate::failure::HtsResult<()>
    {
        crate::site_depth_bci_codec::encode(self, writer)
    }

}

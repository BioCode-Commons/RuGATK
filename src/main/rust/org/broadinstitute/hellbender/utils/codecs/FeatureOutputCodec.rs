//! Output codec dispatch for the two native DepthEvidence traversals.
#![allow(non_snake_case)]
use crate::{
    block_compressed_interval_stream::Writer, depth_evidence::DepthEvidence,
    depth_evidence_bci_codec, failure::HtsResult, feature_output_codec_finder::OutputCodec,
    feature_output_stream::FeatureOutputStream, feature_sink::FeatureSink, rd_codec,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::path::Path;

pub enum DepthSink {
    Text(FeatureOutputStream<DepthEvidence>),
    Binary(Box<Writer>),
}
impl FeatureSink<DepthEvidence> for DepthSink {
    fn write(&mut self, ev: DepthEvidence) -> HtsResult<()> {
        match self {
            Self::Text(w) => w.write(ev),
            Self::Binary(w) => depth_evidence_bci_codec::encode(&ev, w),
        }
    }
    fn close(self) -> HtsResult<()> {
        match self {
            Self::Text(w) => w.close(),
            Self::Binary(w) => Writer::close(*w),
        }
    }
}
impl OutputCodec {
    pub fn getFeatureType(&self) -> &str {
        self.feature_type
    }
    pub fn makeSink(
        &self,
        path: &Path,
        dict: SAMSequenceDictionary,
        samples: &[String],
        level: i32,
    ) -> HtsResult<DepthSink> {
        if self.bci {
            depth_evidence_bci_codec::makeSink(path, dict, samples, level)
                .map(Box::new)
                .map(DepthSink::Binary)
        } else {
            rd_codec::native::makeSink(path, dict, samples, level).map(DepthSink::Text)
        }
    }
}

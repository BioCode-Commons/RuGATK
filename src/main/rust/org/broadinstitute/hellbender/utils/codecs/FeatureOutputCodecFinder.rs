//! Output suffixes registered by GATK's FeatureOutputCodecFinder.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;

#[derive(Clone, Copy)]
pub struct OutputCodec {
    pub feature_type: &'static str,
    pub bci: bool,
}

pub fn find(path: &str) -> HtsResult<OutputCodec> {
    let lower = path.to_ascii_lowercase();
    let stem = if IOUtil::hasBlockCompressedExtension(&lower) {
        lower.rsplit_once('.').map_or(lower.as_str(), |p| p.0)
    } else {
        &lower
    };
    for (suffix, feature_type) in [
        ("baf", "BafEvidence"),
        ("rd", "DepthEvidence"),
        ("pe", "DiscordantPairEvidence"),
        ("sd", "SiteDepth"),
        ("sr", "SplitReadEvidence"),
    ] {
        let bci = lower.ends_with(&format!(".{suffix}.bci"));
        if bci || stem.ends_with(&format!(".{suffix}.txt")) {
            return Ok(OutputCodec { feature_type, bci });
        }
    }
    Err(Failure(
        2,
        format!("No feature output codec found for {path}"),
    ))
}

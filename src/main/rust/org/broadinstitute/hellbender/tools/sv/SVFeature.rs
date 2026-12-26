#![allow(non_snake_case)]
use crate::{failure::HtsResult, sv_features_header::SVFeaturesHeader};
use ruhtsjdk::htsjdk::tribble::Feature;

pub trait SVFeature: Feature + Sized {
    /// The caller supplies the iteration order of the Java Set.
    fn extractSamples(
        &self,
        sampleNames: &[String],
        header: Option<&SVFeaturesHeader>,
    ) -> HtsResult<Self>;
}

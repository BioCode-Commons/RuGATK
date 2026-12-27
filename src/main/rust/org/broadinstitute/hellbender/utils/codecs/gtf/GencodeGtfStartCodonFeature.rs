//! The StartCodon projection retains the inclusive genomic interval read by
//! transcript annotation. The parent transcript carries the strand and name.
use super::GencodeGtfFeature;

pub(crate) struct GencodeGtfStartCodonFeature {
    pub(super) interval: (i32, i32),
}

impl GencodeGtfStartCodonFeature {
    pub(super) fn create(feature: &GencodeGtfFeature) -> Self {
        Self {
            interval: (feature.pos.getStart(), feature.pos.getEnd()),
        }
    }
}

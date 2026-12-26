use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::tribble::Feature;

pub trait FeatureSink<F: Feature> {
    fn write(&mut self, feature: F) -> HtsResult<()>;
    fn close(self) -> HtsResult<()>;
}

//! GATK FeatureMapper interface for coordinate-ordered read traversal.
#![allow(non_snake_case)]
use super::{MappedFeature, ReadContext};
use crate::failure::HtsResult;
use std::rc::Rc;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum FilterStatus {
    None,
    Filtered,
    NoFeatureAndFiltered,
}
pub(super) trait FeatureMapper {
    fn forEachOnRead(&self, context: &Rc<ReadContext>) -> HtsResult<Vec<MappedFeature>>;
    fn noFeatureButFilterAt(&self, context: &ReadContext, start: i32) -> HtsResult<FilterStatus>;
}
